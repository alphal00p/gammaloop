use std::{
    fs::{self, OpenOptions},
    io::{self, Write},
    path::{Path, PathBuf},
    sync::{Arc, LazyLock, Mutex, OnceLock},
    time::Duration,
};

use chrono::{Local, SecondsFormat};
use eyre::Context;
use gammaloop_tracing_filter::{
    strip_ansi_escape_codes, GammaDisplayFormat, GammaLogFilter, LogFormat, LogSink, LogStyle,
    RoutedFieldsVisitor,
};
use indicatif::ProgressState;
use tracing::{level_filters::LevelFilter, Event, Subscriber};
use tracing_indicatif::{filter::IndicatifFilter, style::ProgressStyle, IndicatifLayer};
use tracing_subscriber::field::RecordFields;
use tracing_subscriber::Layer;
use tracing_subscriber::{
    filter::Filtered,
    fmt::FormattedFields,
    fmt::{
        self,
        format::Writer,
        writer::{BoxMakeWriter, MakeWriter},
        FmtContext, FormatEvent, FormatFields,
    },
    layer::SubscriberExt,
    registry::LookupSpan,
    util::SubscriberInitExt,
};

use color_eyre::Result;

fn directive_target(directive: &str) -> &str {
    let trimmed = directive.trim();
    let without_level = trimmed.split('=').next().unwrap_or(trimmed).trim();
    without_level
        .split('[')
        .next()
        .unwrap_or(without_level)
        .trim()
}

fn with_opt_in_stage_timing(user_spec: &str) -> std::borrow::Cow<'_, str> {
    let trimmed = user_spec.trim();
    if trimmed.is_empty() || GammaLogFilter::is_effectively_off(trimmed) {
        return std::borrow::Cow::Borrowed(user_spec);
    }
    // Split on top-level commas (outside `[...]` span filters) and inspect each parsed directive's
    // target rather than matching raw substrings.
    let mut depth = 0usize;
    let mut start = 0usize;
    let mut explicitly_targeted = false;
    for (idx, ch) in trimmed.char_indices() {
        match ch {
            '[' | '{' => depth += 1,
            ']' | '}' => depth = depth.saturating_sub(1),
            ',' if depth == 0 => {
                let target = directive_target(&trimmed[start..idx]);
                if target == "vakint"
                    || target == "vakint::stage_timing"
                    || target.starts_with("vakint::stage_timing::")
                {
                    explicitly_targeted = true;
                    break;
                }
                start = idx + 1;
            }
            _ => {}
        }
    }
    if !explicitly_targeted {
        let target = directive_target(&trimmed[start..]);
        if target == "vakint"
            || target == "vakint::stage_timing"
            || target.starts_with("vakint::stage_timing::")
        {
            explicitly_targeted = true;
        }
    }
    if explicitly_targeted {
        std::borrow::Cow::Borrowed(user_spec)
    } else {
        std::borrow::Cow::Owned(format!("{trimmed},vakint::stage_timing=off"))
    }
}

fn file_filter_from(user_spec: &str) -> Result<GammaLogFilter> {
    let effective = with_opt_in_stage_timing(user_spec);
    GammaLogFilter::parse_with_default(&effective, Some(LevelFilter::WARN)).map_err(Into::into)
}

fn display_filter_from(user_spec: &str) -> Result<GammaLogFilter> {
    let effective = with_opt_in_stage_timing(user_spec);
    GammaLogFilter::parse_with_default(&effective, Some(LevelFilter::OFF))
        .context(format!("Trying to parse filter spec: {user_spec}"))
}

const ENV_FILE_LOG_FILTER: &str = "GL_LOGFILE_FILTER";
const ENV_NO_GL_HARD_WARNINGS: &str = "GL_NO_HARD_WARNINGS";
const ENV_DISPLAY_LOG_FILTER: &str = "GL_DISPLAY_FILTER";
const ENV_ALL_LOG_FILTER: &str = "GL_ALL_LOG_FILTER";

#[derive(Debug, Clone)]
struct StderrLogSpecState {
    base_spec: String,
    override_spec: Option<String>,
}

impl Default for StderrLogSpecState {
    fn default() -> Self {
        let base_spec = if let Ok(all) = std::env::var(ENV_ALL_LOG_FILTER) {
            all
        } else {
            std::env::var(ENV_DISPLAY_LOG_FILTER)
                .ok()
                .unwrap_or_default()
        };
        Self {
            base_spec,
            override_spec: None,
        }
    }
}

impl StderrLogSpecState {
    fn effective_spec(&self) -> &str {
        self.override_spec
            .as_deref()
            .unwrap_or(self.base_spec.as_str())
    }

    fn effective_spec_string(&self) -> String {
        self.effective_spec().to_string()
    }
}

#[derive(Debug, Clone, Default)]
struct FileLogSpecState {
    base_spec: String,
    override_spec: Option<String>,
    hard_disabled_reason: Option<String>,
}

impl FileLogSpecState {
    fn effective_spec(&self) -> &str {
        self.override_spec
            .as_deref()
            .unwrap_or(self.base_spec.as_str())
    }

    fn effective_spec_string(&self) -> String {
        self.effective_spec().to_string()
    }

    fn hard_disabled(&self) -> bool {
        self.hard_disabled_reason.is_some()
    }
}

// Statics to hold the current log specifications
static FILE_LOG_SPEC: LazyLock<Mutex<FileLogSpecState>> = LazyLock::new(|| {
    let base_spec = if let Ok(all) = std::env::var(ENV_ALL_LOG_FILTER) {
        all
    } else {
        std::env::var(ENV_FILE_LOG_FILTER).ok().unwrap_or_default()
    };
    Mutex::new(FileLogSpecState {
        base_spec,
        ..FileLogSpecState::default()
    })
});
static STDERR_LOG_SPEC: LazyLock<Mutex<StderrLogSpecState>> =
    LazyLock::new(|| Mutex::new(StderrLogSpecState::default()));

type ReloadFilterFn = Box<dyn Fn(GammaLogFilter) -> Result<()> + Send + Sync>;

struct FilterHandles {
    file_reload: Option<ReloadFilterFn>,
    stderr_reload: ReloadFilterFn,
}

static FILTER_HANDLES: OnceLock<FilterHandles> = OnceLock::new();

fn detached_filter_handles(file_reload_enabled: bool) -> FilterHandles {
    FilterHandles {
        file_reload: file_reload_enabled.then(|| Box::new(|_| Ok(())) as ReloadFilterFn),
        stderr_reload: Box::new(|_| Ok(())),
    }
}

fn log_filter_env_override(specific_env: &str) -> Option<String> {
    if let Ok(all) = std::env::var(ENV_ALL_LOG_FILTER) {
        Some(all)
    } else {
        std::env::var(specific_env).ok()
    }
}

struct LazyJsonWriterState {
    dir: PathBuf,
    filename: String,
    file: Mutex<Option<fs::File>>,
}

#[derive(Clone)]
struct LazyJsonMakeWriter {
    state: Arc<LazyJsonWriterState>,
}

struct LazyJsonWriter {
    state: Arc<LazyJsonWriterState>,
    buffer: Vec<u8>,
}

impl LazyJsonMakeWriter {
    fn new(dir: PathBuf, filename: String) -> Self {
        Self {
            state: Arc::new(LazyJsonWriterState {
                dir,
                filename,
                file: Mutex::new(None),
            }),
        }
    }
}

impl<'a> MakeWriter<'a> for LazyJsonMakeWriter {
    type Writer = LazyJsonWriter;

    fn make_writer(&'a self) -> Self::Writer {
        LazyJsonWriter {
            state: Arc::clone(&self.state),
            buffer: Vec::new(),
        }
    }
}

impl io::Write for LazyJsonWriter {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        self.buffer.extend_from_slice(buf);

        while let Some(newline_index) = self.buffer.iter().position(|byte| *byte == b'\n') {
            let line = self.buffer.drain(..=newline_index).collect::<Vec<_>>();
            self.write_sanitized_line(&line)?;
        }
        Ok(buf.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        if !self.buffer.is_empty() {
            let line = std::mem::take(&mut self.buffer);
            self.write_sanitized_line(&line)?;
        }
        if let Some(file) = self.state.file.lock().unwrap().as_mut() {
            file.flush()?;
        }
        Ok(())
    }
}

impl LazyJsonWriter {
    fn write_sanitized_line(&self, line: &[u8]) -> io::Result<()> {
        let mut file = self.state.file.lock().unwrap();
        if file.is_none() {
            fs::create_dir_all(&self.state.dir)?;
            let opened = OpenOptions::new()
                .create(true)
                .append(true)
                .open(self.state.dir.join(&self.state.filename))?;
            *file = Some(opened);
        }

        let file = file.as_mut().unwrap();
        let line = sanitize_json_log_line(line);
        file.write_all(&line)
    }
}

fn sanitize_json_log_line(line: &[u8]) -> Vec<u8> {
    let mut trailing_newline = false;
    let line = if let Some(stripped) = line.strip_suffix(b"\n") {
        trailing_newline = true;
        stripped
    } else {
        line
    };

    let sanitized = match serde_json::from_slice::<serde_json::Value>(line) {
        Ok(mut value) => {
            strip_ansi_from_json_value(&mut value);
            serde_json::to_vec(&value).unwrap_or_else(|_| line.to_vec())
        }
        Err(_) => line.to_vec(),
    };

    if trailing_newline {
        let mut with_newline = sanitized;
        with_newline.push(b'\n');
        with_newline
    } else {
        sanitized
    }
}

fn strip_ansi_from_json_value(value: &mut serde_json::Value) {
    match value {
        serde_json::Value::String(string) => {
            *string = strip_ansi_escape_codes(string);
        }
        serde_json::Value::Array(items) => {
            for item in items {
                strip_ansi_from_json_value(item);
            }
        }
        serde_json::Value::Object(map) => {
            for value in map.values_mut() {
                strip_ansi_from_json_value(value);
            }
        }
        serde_json::Value::Null | serde_json::Value::Bool(_) | serde_json::Value::Number(_) => {}
    }
}

fn directive_is_effectively_off(spec: &str) -> bool {
    GammaLogFilter::is_effectively_off(spec)
}

fn file_log_disabled_error(reason: &str) -> color_eyre::Report {
    eyre::eyre!(
        "Cannot enable logfile logging because this session was started with the logfile logger disabled ({reason})"
    )
}

pub fn configure_file_log_boot_mode(disabled: bool, reason: Option<&str>) -> Result<()> {
    let mut state = FILE_LOG_SPEC.lock().unwrap();
    state.hard_disabled_reason = if disabled {
        Some(reason.unwrap_or("CLI boot option").to_string())
    } else {
        None
    };
    if state.hard_disabled() && !directive_is_effectively_off(state.effective_spec()) {
        return Err(file_log_disabled_error(
            state
                .hard_disabled_reason
                .as_deref()
                .unwrap_or("CLI boot option"),
        ));
    }
    Ok(())
}

pub fn file_log_boot_disabled_reason() -> Option<String> {
    FILE_LOG_SPEC.lock().unwrap().hard_disabled_reason.clone()
}

/// Set the file log filter at runtime while preserving required targets.
pub fn set_file_log_filter(user_spec: impl AsRef<str>) -> Result<()> {
    let user_spec = if let Some(file) = log_filter_env_override(ENV_FILE_LOG_FILTER) {
        if std::env::var(ENV_NO_GL_HARD_WARNINGS).is_err() {
            println!(
                "WARNING, file log filter is set to {file}, will override settings {}",
                user_spec.as_ref()
            );
        }
        file
    } else {
        user_spec.as_ref().to_string()
    };
    let effective_spec = {
        let mut state = FILE_LOG_SPEC.lock().unwrap();
        let old_base = state.base_spec.clone();
        state.base_spec = user_spec;
        let effective = state.effective_spec_string();
        if let Some(reason) = state.hard_disabled_reason.clone() {
            if !directive_is_effectively_off(&effective) {
                state.base_spec = old_base;
                return Err(file_log_disabled_error(&reason));
            }
        }
        effective
    };

    let Some(handles) = FILTER_HANDLES.get() else {
        return Ok(());
    };
    let Some(reload) = handles.file_reload.as_ref() else {
        return Ok(());
    };
    let full_spec = file_filter_from(&effective_spec)?;
    reload(full_spec)?;
    Ok(())
}

pub fn set_file_log_filter_override(user_spec: Option<String>) -> Result<()> {
    let effective_spec = {
        let mut state = FILE_LOG_SPEC.lock().unwrap();
        let old_override = state.override_spec.clone();
        state.override_spec = user_spec;
        let effective = state.effective_spec_string();
        if let Some(reason) = state.hard_disabled_reason.clone() {
            if !directive_is_effectively_off(&effective) {
                state.override_spec = old_override;
                return Err(file_log_disabled_error(&reason));
            }
        }
        effective
    };

    let Some(handles) = FILTER_HANDLES.get() else {
        return Ok(());
    };
    let Some(reload) = handles.file_reload.as_ref() else {
        return Ok(());
    };
    let full_spec = file_filter_from(&effective_spec)?;
    reload(full_spec)?;
    Ok(())
}

pub fn clear_file_log_filter_override_on_settings_change() -> Result<()> {
    set_file_log_filter_override(None)
}

/// Set the stderr log filter at runtime.
pub fn set_stderr_log_filter(user_spec: impl AsRef<str>) -> Result<()> {
    let user_spec = if let Some(display) = log_filter_env_override(ENV_DISPLAY_LOG_FILTER) {
        if std::env::var(ENV_NO_GL_HARD_WARNINGS).is_err() {
            println!(
                "WARNING, display log filter is set to {display}, will override settings {}",
                user_spec.as_ref()
            );
        }
        display
    } else {
        user_spec.as_ref().to_string()
    };

    let effective_spec = {
        let mut state = STDERR_LOG_SPEC.lock().unwrap();
        state.base_spec = user_spec;
        state.effective_spec_string()
    };

    let Some(handles) = FILTER_HANDLES.get() else {
        return Ok(());
    };
    let full_spec = display_filter_from(&effective_spec)?;
    // println!("Modifying display filter to: {}", full_spec);
    (handles.stderr_reload)(full_spec)?;
    Ok(())
}

pub fn set_stderr_log_filter_override(user_spec: Option<String>) -> Result<()> {
    let effective_spec = {
        let mut state = STDERR_LOG_SPEC.lock().unwrap();
        state.override_spec = user_spec;
        state.effective_spec_string()
    };

    let Some(handles) = FILTER_HANDLES.get() else {
        return Ok(());
    };
    let full_spec = display_filter_from(&effective_spec)?;
    (handles.stderr_reload)(full_spec)?;
    Ok(())
}

/// Get the current file log filter specification.
pub fn get_file_log_filter() -> String {
    FILE_LOG_SPEC.lock().unwrap().effective_spec_string()
}

/// Get the current stderr log filter specification.
pub fn get_stderr_log_filter() -> String {
    STDERR_LOG_SPEC.lock().unwrap().effective_spec_string()
}

pub fn get_stderr_log_filter_label() -> String {
    let spec = get_stderr_log_filter();
    collapse_scoped_gamma_level(&spec).unwrap_or(spec)
}

fn collapse_scoped_gamma_level(spec: &str) -> Option<String> {
    let (left, right) = spec.split_once(',')?;
    let left = left.trim().strip_prefix("gammaloop_api=")?;
    let right = right.trim().strip_prefix("gammalooprs=")?;
    (left == right).then(|| left.to_string())
}

fn elapsed_subsec(state: &ProgressState, writer: &mut dyn std::fmt::Write) {
    let seconds = state.elapsed().as_secs();
    let sub_seconds = (state.elapsed().as_millis() % 1000) / 100;
    let _ = writer.write_str(&format!("{}.{}s", seconds, sub_seconds));
}

pub(crate) fn init_tracing(dir: impl AsRef<Path>, log_file_name: Option<String>) {
    symbolica::GLOBAL_SETTINGS
        .initialize_tracing
        .store(false, std::sync::atomic::Ordering::Relaxed);
    FILTER_HANDLES.get_or_init(|| {
        let file_state = FILE_LOG_SPEC.lock().unwrap().clone();
        let file_spec = file_state.effective_spec_string();
        // Keep startup filter semantics aligned with runtime reloads.
        let file_filter = file_filter_from(&file_spec).unwrap_or_else(|err| {
            eprintln!(
                "Invalid initial file log filter '{file_spec}': {err}. Falling back to warn."
            );
            file_filter_from("").expect("default file log filter must parse")
        });
        // println!(
        //     "File filter: {file_filter},:{}",
        //     FILE_LOG_SPEC.lock().unwrap().as_str()
        // );
        let stderr_spec = STDERR_LOG_SPEC.lock().unwrap().effective_spec_string();
        // Keep startup filter semantics aligned with runtime reloads.
        let stderr_filter = display_filter_from(&stderr_spec).unwrap_or_else(|err| {
            eprintln!(
                "Invalid initial display log filter '{stderr_spec}': {err}. Falling back to off."
            );
            display_filter_from("").expect("default display log filter must parse")
        });
        // println!(
        //     "Stderr filter: {stderr_filter},:{}",
        //     STDERR_LOG_SPEC.lock().unwrap().as_str()
        // );

        let (file_filter_layer, file_handle) = file_filter.clone().reloadable();
        let (stderr_filter_layer, stderr_handle) = stderr_filter.clone().reloadable();

        // e.g. "2025-08-26T21-05-33.123"
        let ts = Local::now()
            .to_rfc3339_opts(SecondsFormat::Millis, true)
            .replace([':', '+'], "-"); // keep it filename-friendly

        let filename = if let Some(log_name) = log_file_name {
            format!("gammalog-{log_name}.jsonl")
        } else {
            format!("gammalog-{ts}.jsonl")
        };
        let file_writer = BoxMakeWriter::new(LazyJsonMakeWriter::new(
            dir.as_ref().to_path_buf(),
            filename,
        ));

        let json = fmt::layer()
            .event_format(FileJsonFmt)
            .with_writer(file_writer);

        let indicatif_layer = IndicatifLayer::new()
            .with_span_field_formatter(IndicatifPbMsgFields{})
            .with_max_progress_bars(1024, None) .with_progress_style( ProgressStyle::with_template(
                      "{color_start}{span_child_prefix}{span_fields} -- {wide_msg} {elapsed_subsec}{color_end}",
                  )
                  .unwrap()
                  .with_key(
                      "elapsed_subsec",
                      elapsed_subsec,
                  )
                  .with_key(
                      "color_start",
                      |state: &ProgressState, writer: &mut dyn std::fmt::Write| {
                          let elapsed = state.elapsed();

                          if elapsed > Duration::from_secs(60) {
                              // Red
                              let _ = write!(writer, "\x1b[{}m", 1 + 30);
                          } else if elapsed > Duration::from_secs(4) {
                              // Yellow
                              let _ = write!(writer, "\x1b[{}m", 3 + 30);
                          }
                      },
                  )
                  .with_key(
                      "color_end",
                      |state: &ProgressState, writer: &mut dyn std::fmt::Write| {
                          if state.elapsed() > Duration::from_secs(4) {
                              let _ = write!(writer, "\x1b[0m");
                          }
                      },
                  ),
              )
              .with_span_child_prefix_symbol("↳ ")
              .with_span_child_prefix_indent(" ");

        // Pretty status layer for stderr - only show status events
        let status_layer = fmt::layer()
            .with_target(false)
            .event_format(GammaDisplayFormat::dynamic(|| {
                LOG_STYLE_STATE.lock().unwrap().effective_style()
            }))
            .with_writer(indicatif_layer.get_stderr_writer());

        let subscriber = tracing_subscriber::registry()
            .with(Filtered::new(status_layer, stderr_filter_layer))
            .with(indicatif_layer.with_filter(IndicatifFilter::new(false)));

        let init_result = if file_state.hard_disabled() {
            subscriber.try_init()
        } else {
            subscriber
                .with(Filtered::new(json, file_filter_layer))
                .try_init()
        };
        if init_result.is_err() {
            return detached_filter_handles(!file_state.hard_disabled());
        }

        let file_reload = (!file_state.hard_disabled()).then_some(Box::new(move |filter| {
            file_handle.reload(filter);
            Ok(())
        }) as ReloadFilterFn);
        let stderr_reload = Box::new(move |filter| {
            stderr_handle.reload(filter);
            Ok(())
        }) as ReloadFilterFn;

        FilterHandles {
            file_reload,
            stderr_reload,
        }
    });
}

#[derive(Debug, Clone, Default)]
struct LogStyleState {
    base_style: LogStyle,
    format_override: Option<LogFormat>,
}

impl LogStyleState {
    fn effective_style(&self) -> LogStyle {
        let mut style = self.base_style.clone();
        if let Some(log_format) = self.format_override {
            style.log_format = log_format;
        }
        style
    }
}

static LOG_STYLE_STATE: LazyLock<Mutex<LogStyleState>> =
    LazyLock::new(|| Mutex::new(LogStyleState::default()));

pub fn set_log_style(style: LogStyle) {
    LOG_STYLE_STATE.lock().unwrap().base_style = style;
}

pub fn set_log_format_override(log_format: Option<LogFormat>) {
    LOG_STYLE_STATE.lock().unwrap().format_override = log_format;
}

#[derive(Clone, Default)]
struct IndicatifPbMsgFields;

impl<'writer> FormatFields<'writer> for IndicatifPbMsgFields {
    fn format_fields<R: RecordFields>(
        &self,
        mut writer: Writer<'writer>,
        fields: R,
    ) -> std::fmt::Result {
        struct Visitor {
            msg: Option<String>,
        }

        impl tracing::field::Visit for Visitor {
            fn record_debug(&mut self, f: &tracing::field::Field, v: &dyn std::fmt::Debug) {
                if f.name() == "indicatif.pb_msg" {
                    self.msg = Some(format!("{v:?}"));
                }
            }

            fn record_str(&mut self, f: &tracing::field::Field, v: &str) {
                if f.name() == "indicatif.pb_msg" {
                    self.msg = Some(v.to_string());
                }
            }
        }

        let mut v = Visitor { msg: None };
        fields.record(&mut v);
        if let Some(msg) = v.msg {
            write!(writer, "{msg}")?;
        }
        Ok(())
    }
}

#[derive(Clone, Default)]
struct FileJsonFmt;

impl<S, N> FormatEvent<S, N> for FileJsonFmt
where
    S: Subscriber + for<'a> LookupSpan<'a>,
    N: for<'writer> FormatFields<'writer> + 'static,
{
    fn format_event(
        &self,
        ctx: &FmtContext<'_, S, N>,
        mut w: Writer<'_>,
        event: &Event<'_>,
    ) -> std::fmt::Result {
        let now = Local::now().to_rfc3339_opts(SecondsFormat::Millis, true);
        let meta = event.metadata();

        let mut visitor = RoutedFieldsVisitor::for_sink(LogSink::File);
        event.record(&mut visitor);

        let mut payload = serde_json::Map::new();
        payload.insert("timestamp".to_string(), serde_json::Value::String(now));
        payload.insert(
            "level".to_string(),
            serde_json::Value::String(meta.level().to_string()),
        );
        payload.insert(
            "target".to_string(),
            serde_json::Value::String(meta.target().to_string()),
        );

        if let Some(module_path) = meta.module_path() {
            payload.insert(
                "module_path".to_string(),
                serde_json::Value::String(module_path.to_string()),
            );
        }
        if let Some(file) = meta.file() {
            payload.insert(
                "file".to_string(),
                serde_json::Value::String(file.to_string()),
            );
        }
        if let Some(line) = meta.line() {
            payload.insert("line".to_string(), line.into());
        }
        if let Some(message) = visitor.message {
            payload.insert("message".to_string(), serde_json::Value::String(message));
        }

        for (key, value) in visitor.fields {
            payload.insert(key, value);
        }

        if let Some(span) = ctx.lookup_current() {
            let mut current_span = serde_json::Map::new();
            current_span.insert(
                "name".to_string(),
                serde_json::Value::String(span.name().to_string()),
            );
            if let Some(fields) = span.extensions().get::<FormattedFields<N>>() {
                let formatted = fields.to_string();
                if !formatted.is_empty() {
                    current_span.insert("fields".to_string(), serde_json::Value::String(formatted));
                }
            }
            payload.insert("span".to_string(), serde_json::Value::Object(current_span));
        }

        let line = serde_json::to_string(&payload).map_err(|_| std::fmt::Error)?;
        w.write_str(&line)?;
        w.write_char('\n')
    }
}

#[cfg(test)]
mod tests {
    use tracing_subscriber::filter::LevelFilter;

    use super::{
        collapse_scoped_gamma_level, display_filter_from, file_filter_from, get_stderr_log_filter,
        get_stderr_log_filter_label, set_stderr_log_filter, set_stderr_log_filter_override,
        StderrLogSpecState, STDERR_LOG_SPEC,
    };

    struct StderrStateRestore(StderrLogSpecState);

    impl Drop for StderrStateRestore {
        fn drop(&mut self) {
            *STDERR_LOG_SPEC.lock().unwrap() = self.0.clone();
        }
    }

    fn preserve_stderr_filter_state() -> StderrStateRestore {
        StderrStateRestore(STDERR_LOG_SPEC.lock().unwrap().clone())
    }

    #[test]
    fn stderr_filter_override_supersedes_base_and_can_be_cleared() {
        let _guard = crate::LOG_TEST_MUTEX
            .lock()
            .unwrap_or_else(|err| err.into_inner());
        let _restore = preserve_stderr_filter_state();

        set_stderr_log_filter("warn").unwrap();
        set_stderr_log_filter_override(Some("debug".to_string())).unwrap();
        assert_eq!(get_stderr_log_filter(), "debug");

        set_stderr_log_filter("error").unwrap();
        assert_eq!(get_stderr_log_filter(), "debug");

        set_stderr_log_filter_override(None).unwrap();
        assert_eq!(get_stderr_log_filter(), "error");
    }

    #[test]
    fn scoped_gamma_directive_collapses_to_plain_level_label() {
        assert_eq!(
            collapse_scoped_gamma_level("gammaloop_api=debug,gammalooprs=debug"),
            Some("debug".to_string())
        );
        assert_eq!(
            collapse_scoped_gamma_level("gammaloop_api=debug,gammalooprs=info"),
            None
        );
        assert_eq!(
            collapse_scoped_gamma_level("symbolica=debug,gammalooprs=debug"),
            None
        );
    }

    #[test]
    fn stderr_filter_label_prefers_collapsed_scoped_gamma_directive() {
        let _guard = crate::LOG_TEST_MUTEX
            .lock()
            .unwrap_or_else(|err| err.into_inner());
        let _restore = preserve_stderr_filter_state();

        set_stderr_log_filter("warn").unwrap();
        set_stderr_log_filter_override(Some("gammaloop_api=trace,gammalooprs=trace".to_string()))
            .unwrap();
        assert_eq!(get_stderr_log_filter_label(), "trace");

        set_stderr_log_filter_override(None).unwrap();
        assert_eq!(get_stderr_log_filter_label(), "warn");
    }

    #[test]
    fn display_filter_empty_spec_defaults_to_off() {
        assert_eq!(
            display_filter_from("").unwrap().max_level_hint(),
            Some(LevelFilter::OFF)
        );
    }

    #[test]
    fn file_filter_empty_spec_defaults_to_warn() {
        assert_eq!(
            file_filter_from("").unwrap().max_level_hint(),
            Some(LevelFilter::WARN)
        );
    }

    #[test]
    fn display_filter_examples_with_multi_field_groups_parse() {
        for spec in [
            "gammalooprs::uv::forest[{generation,uv}]=debug",
            "gammalooprs::uv::forest[{generation,uv,orientation,dump}]=debug",
            "gammalooprs::uv::forest[{generation,uv,term}]=debug",
            "gammalooprs::integrands::process::amplitude[{integration,subtraction}]=debug",
            "gammalooprs::integrands::process::cross_section[{integration,sample,inspect}]=debug",
            "gammalooprs::integrands::process::cross_section[{integration,cut,solver}]=debug",
        ] {
            assert!(
                display_filter_from(spec).is_ok(),
                "display filter example should parse: {spec}"
            );
        }
    }

    #[test]
    fn file_filter_examples_with_multi_field_groups_parse() {
        let spec = "gammalooprs::uv::forest[{generation,uv,orientation,dump}]=debug";
        assert!(file_filter_from(spec).is_ok());
    }

    #[test]
    fn stage_timing_is_opt_in_for_general_directives() {
        use super::with_opt_in_stage_timing;
        assert_eq!(with_opt_in_stage_timing(""), "");
        assert_eq!(with_opt_in_stage_timing("off"), "off");
        assert_eq!(
            with_opt_in_stage_timing("info"),
            "info,vakint::stage_timing=off"
        );
        // Unrelated vakint subtarget must NOT suppress stage_timing=off.
        assert_eq!(
            with_opt_in_stage_timing("info,vakint::masters=debug"),
            "info,vakint::masters=debug,vakint::stage_timing=off"
        );
        assert_eq!(
            with_opt_in_stage_timing("info,vakint=debug"),
            "info,vakint=debug"
        );
        assert_eq!(
            with_opt_in_stage_timing("info,vakint::stage_timing=info"),
            "info,vakint::stage_timing=info"
        );
        assert!(display_filter_from("info").is_ok());
        assert!(display_filter_from("info,vakint::masters=debug").is_ok());
        assert!(file_filter_from("info").is_ok());
    }
}
