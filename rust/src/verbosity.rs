//! Stderr verbosity shared by the `*-rs` binaries. Stdout and the output files never depend on it.
//!
//! `low` (default): the one-line summaries each tool already prints. `-v` (`medium`): detailed
//! checkpoints (counts kept and removed, thresholds, PCs chosen) and the time of every stage. `-vv`
//! (`high`): everything above plus progress details.

use std::cell::Cell;
use std::fmt;
use std::time::Instant;

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Level {
    Low,
    Medium,
    High,
}

impl Level {
    /// Number of `-v` flags: 0 low, 1 medium, 2 or more high.
    pub fn from_count(count: u8) -> Self {
        match count {
            0 => Level::Low,
            1 => Level::Medium,
            _ => Level::High,
        }
    }
}

/// The `-v` flag, flattened into each tool's clap `Args`.
#[derive(clap::Args, Debug, Clone, Copy)]
pub struct VerbosityArg {
    /// More stderr: -v adds checkpoints and stage times, -vv adds all progress details (stdout and files are unchanged).
    #[arg(short = 'v', action = clap::ArgAction::Count)]
    pub count: u8,
}

/// Per-run gate for stderr detail. Every line is prefixed with the tool name.
pub struct Verbosity {
    tool: &'static str,
    level: Level,
    last: Cell<Instant>,
}

impl Verbosity {
    pub fn new(tool: &'static str, count: u8) -> Self {
        Self { tool, level: Level::from_count(count), last: Cell::new(Instant::now()) }
    }

    pub fn enabled(&self, at: Level) -> bool {
        self.level >= at
    }

    pub fn say(&self, at: Level, msg: fmt::Arguments) {
        if self.enabled(at) {
            eprintln!("{}: {msg}", self.tool);
        }
    }

    pub fn medium(&self, msg: fmt::Arguments) {
        self.say(Level::Medium, msg);
    }

    pub fn high(&self, msg: fmt::Arguments) {
        self.say(Level::High, msg);
    }

    /// Ends a stage: at medium prints its wall time since the previous `lap` (or since start).
    pub fn lap(&self, stage: &str) {
        let now = Instant::now();
        let secs = now.duration_since(self.last.replace(now)).as_secs_f64();
        self.medium(format_args!("{stage}: {secs:.2} s"));
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn count_maps_to_level_and_gates_cumulatively() {
        assert_eq!(Level::from_count(0), Level::Low);
        assert_eq!(Level::from_count(1), Level::Medium);
        assert_eq!(Level::from_count(2), Level::High);
        assert_eq!(Level::from_count(9), Level::High);

        let low = Verbosity::new("t", 0);
        assert!(low.enabled(Level::Low) && !low.enabled(Level::Medium) && !low.enabled(Level::High));
        let med = Verbosity::new("t", 1);
        assert!(med.enabled(Level::Medium) && !med.enabled(Level::High));
        let high = Verbosity::new("t", 2);
        assert!(high.enabled(Level::Medium) && high.enabled(Level::High));
    }
}
