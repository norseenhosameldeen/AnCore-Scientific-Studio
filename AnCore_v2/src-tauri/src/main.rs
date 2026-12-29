// ======================================================================================
// ANCORE SCIENTIFIC STUDIO v2.0.0 — NATIVE RUST / TAURI 1.6 DESKTOP BACKEND
// ======================================================================================

#![cfg_attr(
    all(not(debug_assertions), target_os = "windows"),
    windows_subsystem = "windows"
)]

use serde::Serialize;
use serde_json::{json, Map, Value};
use std::collections::BTreeSet;
use std::fs;
use std::io::{BufRead, BufReader, Read};
use std::path::{Component, Path, PathBuf};
use std::process::{Child, Command, Stdio};
use std::sync::{mpsc, Arc, Mutex};
use std::thread;
use std::time::{Duration, Instant, SystemTime, UNIX_EPOCH};
use tauri::Manager;

const INSTALL_COMMAND: &str = "conda env create -f AnCore_v2/environment_v2.yml";

const STAGE_SCRIPTS: [&str; 6] = [
    "stage1_target_prep.py",
    "stage2_redock_gate.py",
    "stage3_ligand_prep.py",
    "stage4_tri_screening.py",
    "stage5_interaction_fingerprints.py",
    "stage6_md_triage.py",
];

const STAGE_NAMES: [&str; 6] = [
    "Target & Pocket Preparation",
    "Redocking Gate",
    "Ligand Library Preparation",
    "Tri-Scoring Consensus Docking",
    "Interaction Fingerprints",
    "MD Triage",
];

// Display / probe order of every tool reported by `check_environment`.
const TOOL_ORDER: [&str; 15] = [
    "python",
    "vina",
    "obabel",
    "rdkit",
    "meeko",
    "spyrmsd",
    "dimorphite_dl",
    "openmm",
    "pdbfixer",
    "openmmforcefields",
    "openff-toolkit",
    "numpy",
    "scipy",
    "pandas",
    "scikit-learn",
];

// Python probe: one interpreter start, reports every package without heavy imports
// whenever importlib.metadata can answer.
const PY_PROBE: &str = r#"
import sys, json, importlib, importlib.util, importlib.metadata as md
PKGS = {
    "rdkit": ("rdkit", ["rdkit", "rdkit-pypi"]),
    "meeko": ("meeko", ["meeko"]),
    "spyrmsd": ("spyrmsd", ["spyrmsd"]),
    "dimorphite_dl": ("dimorphite_dl", ["dimorphite-dl", "dimorphite_dl"]),
    "openmm": ("openmm", ["openmm"]),
    "pdbfixer": ("pdbfixer", ["pdbfixer"]),
    "openmmforcefields": ("openmmforcefields", ["openmmforcefields"]),
    "openff-toolkit": ("openff.toolkit", ["openff-toolkit"]),
    "numpy": ("numpy", ["numpy"]),
    "scipy": ("scipy", ["scipy"]),
    "pandas": ("pandas", ["pandas"]),
    "scikit-learn": ("sklearn", ["scikit-learn"]),
    "vina_python": ("vina", ["vina"]),
}
out = {"python": sys.version.split()[0], "executable": sys.executable, "packages": {}}
for key, (mod, dists) in PKGS.items():
    try:
        spec = importlib.util.find_spec(mod)
    except Exception:
        spec = None
    if spec is None:
        out["packages"][key] = {"installed": False, "version": None}
        continue
    ver = None
    for d in dists:
        try:
            ver = md.version(d)
            break
        except Exception:
            pass
    if ver is None:
        try:
            m = importlib.import_module(mod)
            ver = str(getattr(m, "__version__", "unknown"))
        except Exception as e:
            out["packages"][key] = {"installed": False, "version": None, "error": str(e)[:200]}
            continue
    out["packages"][key] = {"installed": True, "version": ver}
print("ANCORE_PROBE_JSON=" + json.dumps(out))
"#;

// --------------------------------------------------------------------------------------
// Shared state & event payloads
// --------------------------------------------------------------------------------------

struct ActiveRun {
    child: Child,
    stage: u8,
    cancelled: bool,
}

#[derive(Default)]
pub struct RunningProcess(Arc<Mutex<Option<ActiveRun>>>);

#[derive(Serialize, Clone)]
pub struct LogEvent {
    pub timestamp: String,
    pub stream: String,
    pub stage: u8,
    pub line: String,
}

#[derive(Serialize, Clone)]
pub struct StageDoneEvent {
    pub stage: u8,
    pub exit_code: Option<i32>,
    pub success: bool,
    pub cancelled: bool,
    pub timestamp: String,
}

#[derive(Serialize, Clone)]
pub struct ToolStatus {
    pub status: String,
    pub version: Option<String>,
    pub detail: Option<String>,
}

impl ToolStatus {
    fn ready(version: Option<String>) -> Self {
        ToolStatus { status: "READY".into(), version, detail: None }
    }
    fn missing(detail: Option<String>) -> Self {
        ToolStatus { status: "MISSING".into(), version: None, detail }
    }
    fn is_ready(&self) -> bool {
        self.status == "READY"
    }
}

#[derive(Serialize)]
pub struct VinaStatus {
    pub status: String,
    pub version: Option<String>,
    pub cli: ToolStatus,
    pub python_pkg: ToolStatus,
}

#[derive(Serialize)]
pub struct StageReadiness {
    pub stage: u8,
    pub name: String,
    pub ready: bool,
    pub missing_deps: Vec<String>,
}

#[derive(Serialize)]
pub struct EnvironmentReport {
    pub python_path: String,
    pub tool_order: Vec<String>,
    pub python: ToolStatus,
    pub vina: VinaStatus,
    pub obabel: ToolStatus,
    pub rdkit: ToolStatus,
    pub meeko: ToolStatus,
    pub spyrmsd: ToolStatus,
    pub dimorphite_dl: ToolStatus,
    pub openmm: ToolStatus,
    pub pdbfixer: ToolStatus,
    pub openmmforcefields: ToolStatus,
    #[serde(rename = "openff-toolkit")]
    pub openff_toolkit: ToolStatus,
    pub numpy: ToolStatus,
    pub scipy: ToolStatus,
    pub pandas: ToolStatus,
    #[serde(rename = "scikit-learn")]
    pub scikit_learn: ToolStatus,
    pub stages: Vec<StageReadiness>,
    pub all_ready: bool,
    pub install_command: String,
    pub probe_error: Option<String>,
}

// --------------------------------------------------------------------------------------
// Small helpers
// --------------------------------------------------------------------------------------

fn now_iso() -> String {
    let d = SystemTime::now().duration_since(UNIX_EPOCH).unwrap_or_default();
    let secs = d.as_secs() as i64;
    let days = secs.div_euclid(86_400);
    let rem = secs.rem_euclid(86_400);
    // civil-from-days (Howard Hinnant)
    let z = days + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z.rem_euclid(146_097);
    let yoe = (doe - doe / 1_460 + doe / 36_524 - doe / 146_096) / 365;
    let y = yoe + era * 400;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let day = doy - (153 * mp + 2) / 5 + 1;
    let month = if mp < 10 { mp + 3 } else { mp - 9 };
    let year = if month <= 2 { y + 1 } else { y };
    format!(
        "{:04}-{:02}-{:02}T{:02}:{:02}:{:02}.{:03}Z",
        year,
        month,
        day,
        rem / 3600,
        (rem % 3600) / 60,
        rem % 60,
        d.subsec_millis()
    )
}

fn home_dir() -> Option<PathBuf> {
    std::env::var_os("HOME")
        .or_else(|| std::env::var_os("USERPROFILE"))
        .map(PathBuf::from)
}

/// Locate the `AnCore_v2` directory (the one holding `src/stage1_target_prep.py`).
fn resolve_v2_root() -> PathBuf {
    if let Ok(env_root) = std::env::var("ANCORE_V2_ROOT") {
        let p = PathBuf::from(env_root);
        if p.join("src").join(STAGE_SCRIPTS[0]).is_file() {
            return p;
        }
    }
    let mut starts: Vec<PathBuf> = Vec::new();
    if let Ok(cwd) = std::env::current_dir() {
        starts.push(cwd);
    }
    if let Ok(exe) = std::env::current_exe() {
        if let Some(parent) = exe.parent() {
            starts.push(parent.to_path_buf());
        }
    }
    starts.push(PathBuf::from(env!("CARGO_MANIFEST_DIR")));
    for start in starts {
        for anc in start.ancestors() {
            if anc.join("src").join(STAGE_SCRIPTS[0]).is_file() {
                return anc.to_path_buf();
            }
            let nested = anc.join("AnCore_v2");
            if nested.join("src").join(STAGE_SCRIPTS[0]).is_file() {
                return nested;
            }
        }
    }
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("..")
}

fn read_json_file(path: &Path) -> Value {
    fs::read_to_string(path)
        .ok()
        .and_then(|s| serde_json::from_str(&s).ok())
        .unwrap_or(Value::Null)
}

/// Reject ligand ids that could escape the workspace directory.
fn safe_component(id: &str) -> Result<&str, String> {
    let t = id.trim();
    if t.is_empty() || t.contains('/') || t.contains('\\') || t.contains("..") || t.contains('\0') {
        return Err(format!("Invalid ligand id: {:?}", id));
    }
    Ok(t)
}

/// Run a command, capture stdout+stderr, kill it on timeout.
fn run_capture(cmd: &mut Command, timeout: Duration) -> Result<(Option<i32>, String), String> {
    cmd.stdin(Stdio::null()).stdout(Stdio::piped()).stderr(Stdio::piped());
    let mut child = cmd.spawn().map_err(|e| e.to_string())?;
    let (tx, rx) = mpsc::channel::<String>();
    let mut readers = Vec::new();
    if let Some(mut o) = child.stdout.take() {
        let tx = tx.clone();
        readers.push(thread::spawn(move || {
            let mut s = String::new();
            let _ = o.read_to_string(&mut s);
            let _ = tx.send(s);
        }));
    }
    if let Some(mut e) = child.stderr.take() {
        let tx = tx.clone();
        readers.push(thread::spawn(move || {
            let mut s = String::new();
            let _ = e.read_to_string(&mut s);
            let _ = tx.send(s);
        }));
    }
    drop(tx);
    let deadline = Instant::now() + timeout;
    let code = loop {
        match child.try_wait() {
            Ok(Some(st)) => break st.code(),
            Ok(None) => {
                if Instant::now() >= deadline {
                    let _ = child.kill();
                    let _ = child.wait();
                    return Err(format!("timed out after {}s", timeout.as_secs()));
                }
                thread::sleep(Duration::from_millis(25));
            }
            Err(e) => return Err(e.to_string()),
        }
    };
    for r in readers {
        let _ = r.join();
    }
    let mut text = String::new();
    while let Ok(chunk) = rx.try_recv() {
        text.push_str(&chunk);
    }
    Ok((code, text))
}

/// PATH with the interpreter's own directory first so conda-env CLIs are found.
fn path_with_python_dir(python_path: &str) -> std::ffi::OsString {
    let mut paths: Vec<PathBuf> = Vec::new();
    if let Some(dir) = Path::new(python_path).parent() {
        if !dir.as_os_str().is_empty() {
            paths.push(dir.to_path_buf());
        }
    }
    if let Some(existing) = std::env::var_os("PATH") {
        paths.extend(std::env::split_paths(&existing));
    }
    for extra in ["/opt/homebrew/bin", "/usr/local/bin", "/Library/miniconda3/bin"] {
        paths.push(PathBuf::from(extra));
    }
    std::env::join_paths(paths).unwrap_or_default()
}

fn first_version_token(text: &str) -> Option<String> {
    text.lines()
        .map(str::trim)
        .find(|l| !l.is_empty())
        .map(|l| l.to_string())
}

fn probe_cli(python_path: &str, program: &str, arg: &str) -> ToolStatus {
    let mut cmd = Command::new(program);
    cmd.arg(arg).env("PATH", path_with_python_dir(python_path));
    // Prefer the binary sitting next to the chosen interpreter (conda env).
    if let Some(dir) = Path::new(python_path).parent() {
        let local = dir.join(program);
        if local.is_file() {
            cmd = Command::new(local);
            cmd.arg(arg).env("PATH", path_with_python_dir(python_path));
        }
    }
    match run_capture(&mut cmd, Duration::from_secs(10)) {
        Ok((_, out)) => match first_version_token(&out) {
            Some(line) if !line.to_lowercase().contains("not found") => ToolStatus::ready(Some(line)),
            _ => ToolStatus::missing(Some("no version output".into())),
        },
        Err(e) => ToolStatus::missing(Some(format!("{}: {}", program, e))),
    }
}

fn pkg_status(probe: &Value, key: &str) -> ToolStatus {
    match probe.get("packages").and_then(|p| p.get(key)) {
        Some(v) if v.get("installed").and_then(Value::as_bool) == Some(true) => {
            ToolStatus::ready(v.get("version").and_then(Value::as_str).map(String::from))
        }
        Some(v) => ToolStatus::missing(v.get("error").and_then(Value::as_str).map(String::from)),
        None => ToolStatus::missing(Some("not probed".into())),
    }
}

// --------------------------------------------------------------------------------------
// detect_python_candidates
// --------------------------------------------------------------------------------------

fn valid_python(path: &Path) -> bool {
    if !path.is_file() {
        return false;
    }
    let mut cmd = Command::new(path);
    cmd.args(["-c", "import sys; print(sys.version_info[0])"]);
    matches!(run_capture(&mut cmd, Duration::from_secs(8)), Ok((Some(0), out)) if out.trim().starts_with('3'))
}

#[tauri::command]
fn detect_python_candidates() -> Vec<String> {
    let home = home_dir();
    let mut raw: Vec<PathBuf> = vec![PathBuf::from("/Library/miniconda3/bin/python")];
    let mut conda_roots: Vec<PathBuf> = vec![
        PathBuf::from("/Library/miniconda3"),
        PathBuf::from("/opt/miniconda3"),
        PathBuf::from("/opt/homebrew/Caskroom/miniconda/base"),
        PathBuf::from("/opt/anaconda3"),
    ];
    if let Some(h) = &home {
        for name in ["miniconda3", "miniforge3", "mambaforge", "anaconda3", "micromamba"] {
            conda_roots.push(h.join(name));
        }
        conda_roots.push(h.join(".conda"));
    }
    for root in &conda_roots {
        raw.push(root.join("bin").join("python"));
        raw.push(root.join("bin").join("python3"));
        if let Ok(rd) = fs::read_dir(root.join("envs")) {
            let mut envs: Vec<PathBuf> = rd.filter_map(|e| e.ok()).map(|e| e.path()).collect();
            envs.sort();
            for env in envs {
                raw.push(env.join("bin").join("python"));
                raw.push(env.join("python.exe"));
            }
        }
    }
    if let Ok(prefix) = std::env::var("CONDA_PREFIX") {
        raw.push(PathBuf::from(prefix).join("bin").join("python"));
    }
    // `which python3` equivalent: scan PATH (GUI apps have a thin PATH, so add common dirs).
    let mut path_dirs: Vec<PathBuf> = std::env::var_os("PATH")
        .map(|p| std::env::split_paths(&p).collect())
        .unwrap_or_default();
    for extra in ["/opt/homebrew/bin", "/usr/local/bin", "/usr/bin"] {
        path_dirs.push(PathBuf::from(extra));
    }
    for d in path_dirs {
        raw.push(d.join("python3"));
        raw.push(d.join("python"));
    }

    let mut seen: BTreeSet<PathBuf> = BTreeSet::new();
    let mut out: Vec<String> = Vec::new();
    for p in raw {
        if !p.is_file() {
            continue;
        }
        if !seen.insert(p.clone()) {
            continue;
        }
        if valid_python(&p) {
            out.push(p.to_string_lossy().to_string());
        }
    }
    out
}

// --------------------------------------------------------------------------------------
// check_environment
// --------------------------------------------------------------------------------------

#[tauri::command]
fn check_environment(python_path: String) -> Result<EnvironmentReport, String> {
    let python_path = python_path.trim().to_string();
    if python_path.is_empty() {
        return Err("python_path is empty".into());
    }

    let mut probe = Value::Null;
    let mut probe_error: Option<String> = None;
    {
        let mut cmd = Command::new(&python_path);
        cmd.args(["-c", PY_PROBE]).env("PATH", path_with_python_dir(&python_path));
        match run_capture(&mut cmd, Duration::from_secs(60)) {
            Ok((_, out)) => {
                match out.lines().find_map(|l| l.strip_prefix("ANCORE_PROBE_JSON=")) {
                    Some(js) => match serde_json::from_str::<Value>(js) {
                        Ok(v) => probe = v,
                        Err(e) => probe_error = Some(format!("probe JSON parse error: {}", e)),
                    },
                    None => {
                        let tail: String = out.chars().rev().take(400).collect::<Vec<_>>().into_iter().rev().collect();
                        probe_error = Some(format!("probe produced no result: {}", tail.trim()));
                    }
                }
            }
            Err(e) => probe_error = Some(format!("cannot run {}: {}", python_path, e)),
        }
    }

    let python = match probe.get("python").and_then(Value::as_str) {
        Some(v) => ToolStatus::ready(Some(v.to_string())),
        None => ToolStatus::missing(probe_error.clone()),
    };
    let vina_cli = probe_cli(&python_path, "vina", "--version");
    let obabel = probe_cli(&python_path, "obabel", "-V");
    let vina_py = pkg_status(&probe, "vina_python");
    let vina = VinaStatus {
        status: if vina_cli.is_ready() && vina_py.is_ready() { "READY".into() } else { "MISSING".into() },
        version: vina_py.version.clone().or_else(|| vina_cli.version.clone()),
        cli: vina_cli,
        python_pkg: vina_py,
    };

    let mut report = EnvironmentReport {
        python_path: python_path.clone(),
        tool_order: TOOL_ORDER.iter().map(|s| s.to_string()).collect(),
        python,
        vina,
        obabel,
        rdkit: pkg_status(&probe, "rdkit"),
        meeko: pkg_status(&probe, "meeko"),
        spyrmsd: pkg_status(&probe, "spyrmsd"),
        dimorphite_dl: pkg_status(&probe, "dimorphite_dl"),
        openmm: pkg_status(&probe, "openmm"),
        pdbfixer: pkg_status(&probe, "pdbfixer"),
        openmmforcefields: pkg_status(&probe, "openmmforcefields"),
        openff_toolkit: pkg_status(&probe, "openff-toolkit"),
        numpy: pkg_status(&probe, "numpy"),
        scipy: pkg_status(&probe, "scipy"),
        pandas: pkg_status(&probe, "pandas"),
        scikit_learn: pkg_status(&probe, "scikit-learn"),
        stages: Vec::new(),
        all_ready: false,
        install_command: INSTALL_COMMAND.to_string(),
        probe_error,
    };

    // Stage dependency map derived from the imports / shutil.which() calls in stage1..6 scripts.
    let r = &report;
    let dep = |label: &str, ok: bool| -> Option<String> { if ok { None } else { Some(label.to_string()) } };
    let stage_deps: Vec<Vec<Option<String>>> = vec![
        vec![
            dep("python", r.python.is_ready()),
            dep("numpy", r.numpy.is_ready()),
            dep("openmm", r.openmm.is_ready()),
            dep("pdbfixer", r.pdbfixer.is_ready()),
        ],
        vec![
            dep("python", r.python.is_ready()),
            dep("vina (CLI)", r.vina.cli.is_ready()),
            dep("vina (python package)", r.vina.python_pkg.is_ready()),
            dep("obabel", r.obabel.is_ready()),
            dep("rdkit", r.rdkit.is_ready()),
            dep("meeko", r.meeko.is_ready()),
            dep("spyrmsd", r.spyrmsd.is_ready()),
            dep("numpy", r.numpy.is_ready()),
            dep("scipy", r.scipy.is_ready()),
        ],
        vec![
            dep("python", r.python.is_ready()),
            dep("rdkit", r.rdkit.is_ready()),
            dep("meeko", r.meeko.is_ready()),
            dep("obabel", r.obabel.is_ready()),
            dep("dimorphite_dl", r.dimorphite_dl.is_ready()),
            dep("numpy", r.numpy.is_ready()),
        ],
        vec![
            dep("python", r.python.is_ready()),
            dep("vina (python package)", r.vina.python_pkg.is_ready()),
            dep("obabel", r.obabel.is_ready()),
            dep("rdkit", r.rdkit.is_ready()),
            dep("numpy", r.numpy.is_ready()),
            dep("scipy", r.scipy.is_ready()),
        ],
        vec![
            dep("python", r.python.is_ready()),
            dep("numpy", r.numpy.is_ready()),
            dep("scipy", r.scipy.is_ready()),
        ],
        vec![
            dep("python", r.python.is_ready()),
            dep("openmm", r.openmm.is_ready()),
            dep("pdbfixer", r.pdbfixer.is_ready()),
            dep("openmmforcefields", r.openmmforcefields.is_ready()),
            dep("openff-toolkit", r.openff_toolkit.is_ready()),
            dep("rdkit", r.rdkit.is_ready()),
            dep("numpy", r.numpy.is_ready()),
        ],
    ];
    report.stages = stage_deps
        .into_iter()
        .enumerate()
        .map(|(i, deps)| {
            let missing: Vec<String> = deps.into_iter().flatten().collect();
            StageReadiness {
                stage: (i + 1) as u8,
                name: STAGE_NAMES[i].to_string(),
                ready: missing.is_empty(),
                missing_deps: missing,
            }
        })
        .collect();
    report.all_ready = report.stages.iter().all(|s| s.ready);
    Ok(report)
}

// --------------------------------------------------------------------------------------
// list_workspaces
// --------------------------------------------------------------------------------------

fn manifests_present(dir: &Path) -> Vec<bool> {
    (1..=6)
        .map(|i| dir.join(format!("stage{}_manifest.json", i)).is_file())
        .collect()
}

fn scan_group(base: &Path, group: &str, out: &mut Vec<Value>, preferred: &[&str]) {
    let Ok(rd) = fs::read_dir(base) else { return };
    let mut dirs: Vec<PathBuf> = rd
        .filter_map(|e| e.ok())
        .map(|e| e.path())
        .filter(|p| p.is_dir())
        .collect();
    dirs.sort_by_key(|p| {
        let n = p.file_name().map(|s| s.to_string_lossy().to_string()).unwrap_or_default();
        (preferred.iter().position(|x| *x == n).unwrap_or(usize::MAX), n)
    });
    for d in dirs {
        let name = d.file_name().map(|s| s.to_string_lossy().to_string()).unwrap_or_default();
        let flags = manifests_present(&d);
        let has_raw = d.join(format!("{}_raw.pdb", name)).is_file() || d.join("00_Inputs").is_dir();
        // skip suite-level stage folders (01_Stage1_..., 02_Stage2_...) and unrelated dirs
        if !flags.iter().any(|b| *b) && !has_raw {
            continue;
        }
        let mut manifests = Map::new();
        for (i, present) in flags.iter().enumerate() {
            manifests.insert(format!("stage{}_manifest.json", i + 1), json!(present));
        }
        out.push(json!({
            "target": name,
            "group": group,
            "path": d.to_string_lossy(),
            "manifests": Value::Object(manifests),
            "stages_present": flags.iter().enumerate().filter(|(_, b)| **b).map(|(i, _)| i + 1).collect::<Vec<_>>(),
            "has_stage6_dir": d.join("06_Stage6_MD_Triage").is_dir(),
        }));
    }
}

#[tauri::command]
fn list_workspaces() -> Result<Value, String> {
    let root = resolve_v2_root();
    let mut items: Vec<Value> = Vec::new();
    scan_group(&root.join("benchmarks_dekois2"), "DEKOIS 2.0", &mut items, &[]);
    scan_group(
        &root.join("workspaces_test"),
        "Validation",
        &mut items,
        &["1STP", "1IEP", "1IEP_APO_BOX", "1M17"],
    );
    Ok(json!({ "root": root.to_string_lossy(), "workspaces": items }))
}

// --------------------------------------------------------------------------------------
// load_workspace
// --------------------------------------------------------------------------------------

fn parse_csv(text: &str) -> Vec<Vec<String>> {
    let mut rows: Vec<Vec<String>> = Vec::new();
    let mut row: Vec<String> = Vec::new();
    let mut field = String::new();
    let mut in_quotes = false;
    let mut chars = text.trim_start_matches('\u{feff}').chars().peekable();
    while let Some(c) = chars.next() {
        if in_quotes {
            if c == '"' {
                if chars.peek() == Some(&'"') {
                    field.push('"');
                    chars.next();
                } else {
                    in_quotes = false;
                }
            } else {
                field.push(c);
            }
        } else {
            match c {
                '"' => in_quotes = true,
                ',' => row.push(std::mem::take(&mut field)),
                '\r' => {}
                '\n' => {
                    row.push(std::mem::take(&mut field));
                    rows.push(std::mem::take(&mut row));
                }
                _ => field.push(c),
            }
        }
    }
    if !field.is_empty() || !row.is_empty() {
        row.push(field);
        rows.push(row);
    }
    rows.retain(|r| !(r.len() == 1 && r[0].is_empty()));
    rows
}

fn cell_value(column: &str, raw: &str) -> Value {
    const TEXT_COLUMNS: [&str; 6] = ["pdb_id", "ligand_id", "name", "role", "status", "error"];
    if raw.is_empty() {
        return Value::Null;
    }
    if TEXT_COLUMNS.contains(&column) {
        return Value::String(raw.to_string());
    }
    match raw.parse::<f64>() {
        Ok(f) if f.is_finite() => {
            if let Ok(i) = raw.parse::<i64>() {
                json!(i)
            } else {
                json!(f)
            }
        }
        _ => Value::String(raw.to_string()),
    }
}

/// Full CSV table as {path, columns, n_rows, rows:[{col: value}]}; Null when missing/unreadable.
fn read_csv_table(path: &Path) -> Value {
    let Ok(text) = fs::read_to_string(path) else { return Value::Null };
    let rows = parse_csv(&text);
    let Some((header, body)) = rows.split_first() else { return Value::Null };
    let records: Vec<Value> = body
        .iter()
        .map(|r| {
            let mut m = Map::new();
            for (i, col) in header.iter().enumerate() {
                m.insert(col.clone(), cell_value(col, r.get(i).map(String::as_str).unwrap_or("")));
            }
            Value::Object(m)
        })
        .collect();
    json!({
        "path": path.to_string_lossy(),
        "columns": header,
        "n_rows": records.len(),
        "rows": records,
    })
}

#[tauri::command]
fn load_workspace(workspace_dir: String) -> Result<Value, String> {
    let ws = PathBuf::from(workspace_dir.trim());
    if !ws.is_dir() {
        return Err(format!("Workspace directory not found: {}", ws.display()));
    }
    let name = ws.file_name().map(|s| s.to_string_lossy().to_string()).unwrap_or_default();

    let mut manifests = Map::new();
    for i in 1..=6 {
        manifests.insert(
            format!("stage{}", i),
            read_json_file(&ws.join(format!("stage{}_manifest.json", i))),
        );
    }

    let stage4 = read_csv_table(
        &ws.join("04_Stage4_Consensus_Docking").join("consensus_docking_ranking.csv"),
    );

    // Stage 5: every *fingerprint*.csv
    let mut fp_tables: Vec<Value> = Vec::new();
    if let Ok(rd) = fs::read_dir(ws.join("05_Stage5_Interaction_Fingerprints")) {
        let mut files: Vec<PathBuf> = rd
            .filter_map(|e| e.ok())
            .map(|e| e.path())
            .filter(|p| {
                let n = p.file_name().map(|s| s.to_string_lossy().to_lowercase()).unwrap_or_default();
                n.contains("fingerprint") && n.ends_with(".csv")
            })
            .collect();
        files.sort();
        for f in files {
            let mut t = read_csv_table(&f);
            if let Value::Object(m) = &mut t {
                m.insert(
                    "file".into(),
                    json!(f.file_name().map(|s| s.to_string_lossy().to_string()).unwrap_or_default()),
                );
            }
            if !t.is_null() {
                fp_tables.push(t);
            }
        }
    }
    let stage5 = if fp_tables.is_empty() { Value::Null } else { Value::Array(fp_tables) };

    let s6_dir = ws.join("06_Stage6_MD_Triage");
    let stage6 = read_csv_table(&s6_dir.join("stage6_triage_summary.csv"));

    // Mode C production bundles
    let export_dir = s6_dir.join("production_export");
    let mut bundles: Vec<Value> = Vec::new();
    if let Ok(rd) = fs::read_dir(&export_dir) {
        let mut dirs: Vec<PathBuf> = rd.filter_map(|e| e.ok()).map(|e| e.path()).filter(|p| p.is_dir()).collect();
        dirs.sort();
        for d in dirs {
            let mut files: Vec<String> = fs::read_dir(&d)
                .map(|rd| {
                    rd.filter_map(|e| e.ok())
                        .map(|e| e.file_name().to_string_lossy().to_string())
                        .collect()
                })
                .unwrap_or_default();
            files.sort();
            bundles.push(json!({
                "ligand_id": d.file_name().map(|s| s.to_string_lossy().to_string()).unwrap_or_default(),
                "path": d.to_string_lossy(),
                "files": files,
                "bundle_manifest": read_json_file(&d.join("production_bundle_manifest.json")),
            }));
        }
    }
    let has_bundles = !bundles.is_empty();

    let mut stages_present = Vec::new();
    for i in 1..=6 {
        if !manifests.get(&format!("stage{}", i)).map(Value::is_null).unwrap_or(true) {
            stages_present.push(i);
        }
    }

    Ok(json!({
        "name": name,
        "workspace_dir": ws.to_string_lossy(),
        "stages_present": stages_present,
        "manifests": Value::Object(manifests),
        "stage4_ranking": stage4,
        "stage5_fingerprints": stage5,
        "stage6_triage_summary": stage6,
        "production_export": {
            "exists": export_dir.is_dir(),
            "path": export_dir.to_string_lossy(),
            "has_bundles": has_bundles,
            "bundles": bundles,
        },
    }))
}

// --------------------------------------------------------------------------------------
// load_structure_files
// --------------------------------------------------------------------------------------

#[tauri::command]
fn load_structure_files(workspace_dir: String, ligand_id: Option<String>) -> Result<Value, String> {
    let ws = PathBuf::from(workspace_dir.trim());
    if !ws.is_dir() {
        return Err(format!("Workspace directory not found: {}", ws.display()));
    }
    let s1 = ws.join("01_Stage1_Target_and_Pocket");
    let receptor_path = ["receptor_prepared_pH74_minimized.pdb", "receptor_isolated_chain.pdb"]
        .iter()
        .map(|n| s1.join(n))
        .find(|p| p.is_file());
    let receptor_text = match &receptor_path {
        Some(p) => Some(fs::read_to_string(p).map_err(|e| format!("{}: {}", p.display(), e))?),
        None => None,
    };

    let sdf_dir = ws.join("04_Stage4_Consensus_Docking").join("docked_poses_sdf");
    let mut available: Vec<String> = fs::read_dir(&sdf_dir)
        .map(|rd| {
            rd.filter_map(|e| e.ok())
                .filter_map(|e| e.file_name().to_string_lossy().strip_suffix("_docked.sdf").map(String::from))
                .collect()
        })
        .unwrap_or_default();
    available.sort();

    let requested = ligand_id.as_deref().map(str::trim).filter(|s| !s.is_empty());
    let wants_cocrystal = matches!(
        requested.map(|s| s.to_uppercase()).as_deref(),
        None | Some("COCRYSTAL") | Some("REDOCK") | Some("COCRYSTAL_REF")
    );

    let mut ligand: Option<(PathBuf, &str, String)> = None; // (path, format, id)
    if !wants_cocrystal {
        let lid = safe_component(requested.unwrap_or_default())?.to_string();
        let p = sdf_dir.join(format!("{}_docked.sdf", lid));
        if p.is_file() {
            ligand = Some((p, "sdf", lid));
        } else {
            return Err(format!("No docked pose SDF for ligand '{}' at {}", lid, p.display()));
        }
    } else {
        let candidates = [
            ws.join("02_Stage2_Redocking_Gate").join("cocrystal_reference_ligand.pdb"),
            s1.join("cocrystal_reference_ligand.pdb"),
        ];
        if let Some(p) = candidates.into_iter().find(|p| p.is_file()) {
            ligand = Some((p, "pdb", "COCRYSTAL".to_string()));
        }
    }

    let (ligand_text, ligand_format, ligand_path, ligand_name) = match ligand {
        Some((p, fmt, id)) => (
            Some(fs::read_to_string(&p).map_err(|e| format!("{}: {}", p.display(), e))?),
            Some(fmt.to_string()),
            Some(p.to_string_lossy().to_string()),
            Some(id),
        ),
        None => (None, None, None, None),
    };

    Ok(json!({
        "workspace_dir": ws.to_string_lossy(),
        "receptor_pdb": receptor_text,
        "receptor_path": receptor_path.map(|p| p.to_string_lossy().to_string()),
        "ligand_id": ligand_name,
        "ligand_text": ligand_text,
        "ligand_format": ligand_format,
        "ligand_path": ligand_path,
        "available_ligands": available,
    }))
}

// --------------------------------------------------------------------------------------
// run_stage_command / cancel_running_stage
// --------------------------------------------------------------------------------------

fn spawn_stream_reader<R: Read + Send + 'static>(
    app: tauri::AppHandle,
    reader: R,
    stream: &'static str,
    stage: u8,
) -> thread::JoinHandle<()> {
    thread::spawn(move || {
        let mut br = BufReader::new(reader);
        let mut buf: Vec<u8> = Vec::new();
        loop {
            buf.clear();
            match br.read_until(b'\n', &mut buf) {
                Ok(0) | Err(_) => break,
                Ok(_) => {
                    let line = String::from_utf8_lossy(&buf)
                        .trim_end_matches(['\n', '\r'])
                        .to_string();
                    let _ = app.emit_all(
                        "ancore-log",
                        LogEvent { timestamp: now_iso(), stream: stream.to_string(), stage, line },
                    );
                }
            }
        }
    })
}

fn signal_group(pid: u32, force: bool) {
    #[cfg(unix)]
    {
        let sig = if force { "-KILL" } else { "-TERM" };
        let _ = Command::new("kill").args([sig, "--", &format!("-{}", pid)]).status();
    }
    #[cfg(windows)]
    {
        let _ = force;
        let _ = Command::new("taskkill").args(["/PID", &pid.to_string(), "/T", "/F"]).status();
    }
}

#[tauri::command]
fn run_stage_command(
    app: tauri::AppHandle,
    state: tauri::State<RunningProcess>,
    python_path: String,
    stage: u8,
    args: Vec<String>,
    cwd: String,
) -> Result<Value, String> {
    if !(1..=6).contains(&stage) {
        return Err(format!("Invalid stage {} (expected 1-6)", stage));
    }
    if python_path.trim().is_empty() {
        return Err("python_path is empty".into());
    }
    let root = resolve_v2_root();
    let script = root.join("src").join(STAGE_SCRIPTS[(stage - 1) as usize]);
    if !script.is_file() {
        return Err(format!("Stage script not found: {}", script.display()));
    }
    let work_dir = if cwd.trim().is_empty() {
        root.parent().map(Path::to_path_buf).unwrap_or_else(|| root.clone())
    } else {
        PathBuf::from(cwd.trim())
    };
    if !work_dir.is_dir() {
        return Err(format!("Working directory not found: {}", work_dir.display()));
    }

    let mut guard = state.0.lock().map_err(|_| "process state poisoned".to_string())?;
    if let Some(active) = guard.as_ref() {
        return Err(format!("Stage {} is already running; cancel it first.", active.stage));
    }

    let mut cmd = Command::new(python_path.trim());
    cmd.arg("-u")
        .arg(&script)
        .args(&args)
        .current_dir(&work_dir)
        .env("PYTHONUNBUFFERED", "1")
        .env("PATH", path_with_python_dir(python_path.trim()))
        .stdin(Stdio::null())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped());
    #[cfg(unix)]
    {
        use std::os::unix::process::CommandExt;
        cmd.process_group(0); // own group so cancel also stops multiprocessing workers
    }

    let mut child = cmd
        .spawn()
        .map_err(|e| format!("Failed to start {}: {}", python_path, e))?;
    let pid = child.id();
    let stdout = child.stdout.take();
    let stderr = child.stderr.take();
    *guard = Some(ActiveRun { child, stage, cancelled: false });
    drop(guard);

    let _ = app.emit_all(
        "ancore-log",
        LogEvent {
            timestamp: now_iso(),
            stream: "system".into(),
            stage,
            line: format!("$ {} -u {} {}", python_path.trim(), script.display(), args.join(" ")),
        },
    );

    let mut readers = Vec::new();
    if let Some(o) = stdout {
        readers.push(spawn_stream_reader(app.clone(), o, "stdout", stage));
    }
    if let Some(e) = stderr {
        readers.push(spawn_stream_reader(app.clone(), e, "stderr", stage));
    }

    let shared = state.0.clone();
    let app_done = app.clone();
    thread::spawn(move || {
        let (code, cancelled) = loop {
            {
                let mut g = match shared.lock() {
                    Ok(g) => g,
                    Err(_) => break (None, false),
                };
                match g.as_mut() {
                    Some(run) => match run.child.try_wait() {
                        Ok(Some(st)) => {
                            let cancelled = run.cancelled;
                            #[cfg(unix)]
                            let code = {
                                use std::os::unix::process::ExitStatusExt;
                                st.code().or_else(|| st.signal().map(|s| -s))
                            };
                            #[cfg(not(unix))]
                            let code = st.code();
                            *g = None;
                            break (code, cancelled);
                        }
                        Ok(None) => {}
                        Err(_) => {
                            let cancelled = run.cancelled;
                            *g = None;
                            break (None, cancelled);
                        }
                    },
                    None => break (None, true),
                }
            }
            thread::sleep(Duration::from_millis(100));
        };
        for r in readers {
            let _ = r.join();
        }
        let _ = app_done.emit_all(
            "ancore-stage-done",
            StageDoneEvent {
                stage,
                exit_code: code,
                success: code == Some(0),
                cancelled,
                timestamp: now_iso(),
            },
        );
    });

    Ok(json!({ "started": true, "stage": stage, "pid": pid, "script": script.to_string_lossy(), "cwd": work_dir.to_string_lossy() }))
}

#[tauri::command]
fn cancel_running_stage(state: tauri::State<RunningProcess>) -> Result<Value, String> {
    let mut guard = state.0.lock().map_err(|_| "process state poisoned".to_string())?;
    match guard.as_mut() {
        None => Ok(json!({ "cancelled": false, "reason": "no stage is running" })),
        Some(run) => {
            run.cancelled = true;
            let pid = run.child.id();
            let stage = run.stage;
            signal_group(pid, false);
            drop(guard);
            // Escalate if the process ignores SIGTERM.
            let shared = state.0.clone();
            thread::spawn(move || {
                thread::sleep(Duration::from_secs(4));
                if let Ok(mut g) = shared.lock() {
                    if let Some(run) = g.as_mut() {
                        if run.child.id() == pid {
                            signal_group(pid, true);
                            let _ = run.child.kill();
                        }
                    }
                }
            });
            Ok(json!({ "cancelled": true, "stage": stage, "pid": pid }))
        }
    }
}

// --------------------------------------------------------------------------------------
// save_text_or_base64_file
// --------------------------------------------------------------------------------------

fn decode_base64(input: &str) -> Result<Vec<u8>, String> {
    let body = match input.find("base64,") {
        Some(i) if input.trim_start().starts_with("data:") => &input[i + 7..],
        _ => input,
    };
    let mut out = Vec::with_capacity(body.len() / 4 * 3);
    let mut acc: u32 = 0;
    let mut bits = 0u8;
    for b in body.bytes() {
        let v = match b {
            b'A'..=b'Z' => b - b'A',
            b'a'..=b'z' => b - b'a' + 26,
            b'0'..=b'9' => b - b'0' + 52,
            b'+' | b'-' => 62,
            b'/' | b'_' => 63,
            b'=' | b' ' | b'\n' | b'\r' | b'\t' => continue,
            _ => return Err(format!("invalid base64 character: {:?}", b as char)),
        };
        acc = (acc << 6) | v as u32;
        bits += 6;
        if bits >= 8 {
            bits -= 8;
            out.push((acc >> bits) as u8);
            acc &= (1 << bits) - 1;
        }
    }
    Ok(out)
}

#[tauri::command]
fn save_text_or_base64_file(path: String, content: String, is_base64: bool) -> Result<String, String> {
    let p = PathBuf::from(path.trim());
    if p.as_os_str().is_empty() || p.components().any(|c| matches!(c, Component::ParentDir)) {
        return Err(format!("Invalid output path: {:?}", path));
    }
    if let Some(parent) = p.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).map_err(|e| format!("{}: {}", parent.display(), e))?;
        }
    }
    let bytes = if is_base64 { decode_base64(&content)? } else { content.into_bytes() };
    fs::write(&p, &bytes).map_err(|e| format!("{}: {}", p.display(), e))?;
    Ok(p.to_string_lossy().to_string())
}

// --------------------------------------------------------------------------------------

fn main() {
    tauri::Builder::default()
        .manage(RunningProcess::default())
        .invoke_handler(tauri::generate_handler![
            detect_python_candidates,
            check_environment,
            list_workspaces,
            load_workspace,
            load_structure_files,
            run_stage_command,
            cancel_running_stage,
            save_text_or_base64_file
        ])
        .run(tauri::generate_context!())
        .expect("error while running AnCore Scientific Studio");
}
