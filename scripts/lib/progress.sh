# Sourced by the scripts: start and stop the live progress display of a phase.
# See lib/progress.py for what is shown and where.
PROGRESS_PY="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/progress.py"
PROGRESS_PID=""

# progress_start [options of progress.py] -- FILE...   (the files the phase reads)
progress_start() {
  progress_stop
  [[ "${PROGRESS_STYLE:-auto}" == off ]] && return 0
  command -v python3 >/dev/null 2>&1 || return 0
  local pf
  pf=$(mktemp "${TMPDIR:-/tmp}/progress.XXXXXX") || return 0
  # Started from a subshell so that it is not one of this shell's jobs: a plain
  # "wait" in the calling script must not wait for it.
  ( python3 "$PROGRESS_PY" --parent $$ "$@" & echo $! > "$pf" )
  PROGRESS_PID=$(cat "$pf" 2>/dev/null)
  rm -f "$pf"
}

progress_stop() {
  [[ -n "${PROGRESS_PID:-}" ]] || return 0
  kill "$PROGRESS_PID" 2>/dev/null
  local i
  for i in 1 2 3 4 5 6 7 8 9 10; do   # let it erase its line before the next message
    kill -0 "$PROGRESS_PID" 2>/dev/null || break
    sleep 0.05
  done
  PROGRESS_PID=""
}

# Seconds as H:MM:SS (with days when needed).
hms() {
  local s=$1 d
  d=$(( s / 86400 )); s=$(( s % 86400 ))
  [[ $d -gt 0 ]] && printf '%dd ' "$d"
  printf '%d:%02d:%02d' $(( s / 3600 )) $(( s % 3600 / 60 )) $(( s % 60 ))
}
