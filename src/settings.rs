//! Paths, constants and logging (mirrors app/settings.py).

use anyhow::{bail, Context, Result};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::sync::atomic::{AtomicU8, Ordering};

pub const APP_NAME: &str = "Resistance Gene Identifier";
pub const SOFTWARE_VERSION: &str = "6.0.8";
pub const SOFTWARE_SUMMARY: &str = "Use the Resistance Gene Identifier to predict resistome(s) from protein or nucleotide data based on homology and SNP models. Check https://card.mcmaster.ca/download for software and data updates. Receive email notification of monthly CARD updates via the CARD Mailing List (https://mailman.mcmaster.ca/mailman/listinfo/card-l)";

fn script_path() -> PathBuf {
    std::env::current_exe()
        .ok()
        .and_then(|p| p.canonicalize().ok())
        .and_then(|p| p.parent().map(|d| d.to_path_buf()))
        .unwrap_or_else(|| PathBuf::from("."))
}

/// `path` in settings.py: BLAST/DIAMOND database directory (`DB_PATH`).
pub fn db_path() -> PathBuf {
    std::env::var_os("DB_PATH").map(PathBuf::from).unwrap_or_else(|| script_path().join("_db"))
}

/// `data_path` in settings.py: card.json and annotation files (`DATA_PATH`).
pub fn data_path() -> PathBuf {
    std::env::var_os("DATA_PATH").map(PathBuf::from).unwrap_or_else(|| script_path().join("_data"))
}

/// `LOCAL_DATABASE` in settings.py.
pub fn local_database() -> PathBuf {
    std::env::current_dir().unwrap_or_else(|_| PathBuf::from(".")).join("localDB")
}

/// (db, data) directories for a command honouring `--local`.
pub fn locations(local: bool) -> (PathBuf, PathBuf) {
    if local {
        (local_database(), local_database())
    } else {
        (db_path(), data_path())
    }
}

// ------------------------------------------------------------------ logging

static LEVEL: AtomicU8 = AtomicU8::new(30);

pub fn set_debug(on: bool) {
    if on {
        LEVEL.store(10, Ordering::Relaxed);
    }
}

pub fn log_enabled(level: u8) -> bool {
    level >= LEVEL.load(Ordering::Relaxed)
}

pub fn timestamp() -> String {
    let now = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap_or_default();
    let secs = now.as_secs() as i64;
    let ms = now.subsec_millis();
    let days = secs.div_euclid(86400);
    let rem = secs.rem_euclid(86400);
    // civil-from-days (Howard Hinnant)
    let z = days + 719468;
    let era = z.div_euclid(146097);
    let doe = z - era * 146097;
    let yoe = (doe - doe / 1460 + doe / 36524 - doe / 146096) / 365;
    let y = yoe + era * 400;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    let y = if m <= 2 { y + 1 } else { y };
    format!(
        "{:04}-{:02}-{:02} {:02}:{:02}:{:02},{:03}",
        y,
        m,
        d,
        rem / 3600,
        (rem % 3600) / 60,
        rem % 60,
        ms
    )
}

#[macro_export]
macro_rules! log_at {
    ($lvl:expr, $name:expr, $($arg:tt)*) => {
        if $crate::settings::log_enabled($lvl) {
            eprintln!("{} {} : ({}) : {}", $name, $crate::settings::timestamp(), module_path!(), format!($($arg)*));
        }
    };
}
#[macro_export]
macro_rules! debug { ($($arg:tt)*) => { $crate::log_at!(10, "DEBUG", $($arg)*) }; }
#[macro_export]
macro_rules! info { ($($arg:tt)*) => { $crate::log_at!(20, "INFO", $($arg)*) }; }
#[macro_export]
macro_rules! warning { ($($arg:tt)*) => { $crate::log_at!(30, "WARNING", $($arg)*) }; }
#[macro_export]
macro_rules! error { ($($arg:tt)*) => { $crate::log_at!(40, "ERROR", $($arg)*) }; }

// --------------------------------------------------------- external tools

/// Logs how long an external command took, at debug level, when it goes out of scope.
pub struct Timed {
    what: String,
    t0: std::time::Instant,
}

impl Timed {
    pub fn new(what: &str) -> Self {
        Timed { what: what.to_string(), t0: std::time::Instant::now() }
    }
}

impl Drop for Timed {
    fn drop(&mut self) {
        crate::debug!("took {:.2}s: {}", self.t0.elapsed().as_secs_f64(), self.what);
    }
}


/// Run an external program (no shell), returning its exit status.
/// stdout/stderr are discarded unless `quiet` is false, in which case they are inherited.
pub fn run_tool(program: &str, args: &[&str], quiet_stdout: bool, quiet_stderr: bool) -> Result<std::process::ExitStatus> {
    crate::debug!("run: {} {}", program, args.join(" "));
    let _t = Timed::new(program);
    let mut cmd = Command::new(program);
    cmd.args(args);
    cmd.env("BLAST_USAGE_REPORT", "false");
    if quiet_stdout {
        cmd.stdout(Stdio::null());
    }
    if quiet_stderr {
        cmd.stderr(Stdio::null());
    }
    let status = cmd
        .status()
        .with_context(|| format!("failed to run `{program}` (is it installed and on PATH?)"))?;
    Ok(status)
}

/// Run an external program writing its stdout to `out`.
pub fn run_tool_to_file(program: &str, args: &[&str], out: &Path, append: bool, quiet_stderr: bool) -> Result<std::process::ExitStatus> {
    crate::debug!("run: {} {} > {}", program, args.join(" "), out.display());
    let _t = Timed::new(program);
    let f = std::fs::OpenOptions::new()
        .create(true)
        .write(true)
        .append(append)
        .truncate(!append)
        .open(out)
        .with_context(|| format!("cannot write {}", out.display()))?;
    let mut cmd = Command::new(program);
    cmd.args(args).stdout(f);
    cmd.env("BLAST_USAGE_REPORT", "false");
    if quiet_stderr {
        cmd.stderr(Stdio::null());
    }
    let status = cmd
        .status()
        .with_context(|| format!("failed to run `{program}` (is it installed and on PATH?)"))?;
    Ok(status)
}

/// Run a shell pipeline exactly as RGI does with `subprocess.run(..., shell=True, check=True)`.
pub fn run_shell_checked(cmdline: &str) -> Result<()> {
    crate::debug!("sh: {}", cmdline);
    let _t = Timed::new(cmdline.split_whitespace().next().unwrap_or("sh"));
    let status = Command::new("sh")
        .arg("-c")
        .arg(cmdline)
        .status()
        .context("failed to spawn sh")?;
    if !status.success() {
        bail!("Command '{}' returned non-zero exit status {}.", cmdline, status.code().unwrap_or(-1));
    }
    Ok(())
}

/// `os.system(cmd)`: run through /bin/sh and ignore the exit status, as RGI does.
pub fn run_shell_ignored(cmdline: &str) -> Result<()> {
    crate::debug!("sh: {}", cmdline);
    let _t = Timed::new(cmdline.split_whitespace().next().unwrap_or("sh"));
    Command::new("sh").arg("-c").arg(cmdline).status().context("failed to spawn sh")?;
    Ok(())
}

/// A path as a `String`, for building the command lines RGI passes to the shell.
pub fn ps(p: &Path) -> String {
    p.to_string_lossy().into_owned()
}

/// Quote a path for inclusion in a POSIX shell command.
pub fn sh_quote(p: &Path) -> String {
    let s = p.to_string_lossy();
    if s.chars().all(|c| c.is_ascii_alphanumeric() || "/._-+:=,@%".contains(c)) {
        s.into_owned()
    } else {
        format!("'{}'", s.replace('\'', "'\\''"))
    }
}

pub fn cpu_count() -> usize {
    std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1)
}

pub fn ensure_dir(p: &Path) -> Result<()> {
    if !p.exists() {
        std::fs::create_dir_all(p).with_context(|| format!("cannot create {}", p.display()))?;
    }
    Ok(())
}
