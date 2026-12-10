# Sourced by the scripts. If setup_tools.sh built its own samtools, use it in
# preference to the system one.
if [[ -n "${HOME:-}" && -x "$HOME/.local/opt/samtools/bin/samtools" ]]; then
  case ":$PATH:" in
    *":$HOME/.local/opt/samtools/bin:"*) ;;
    *) PATH="$HOME/.local/opt/samtools/bin:$PATH" ;;
  esac
  export PATH
fi
