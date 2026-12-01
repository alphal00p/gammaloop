{pkgs}: {
  pname,
  src,
  nativeBuildInputs,
  buildPhaseCargoCommand,
  postPatch ? "",
  environment ? {},
  disallowedRequisites ? [],
}:
assert pkgs.lib.assertMsg (
  !(environment ? SYMBOLICA_LICENSE || environment ? SYMBOLICA_LICENSE_SIGNED)
) "Native CI runtime licenses must come from the invoking user's environment"; let
  inherit (pkgs) lib;
in pkgs.writeShellApplication {
  name = pname;
  derivationArgs = lib.optionalAttrs (disallowedRequisites != []) {
    inherit disallowedRequisites;
    disallowedReferences = disallowedRequisites;
  };
  runtimeInputs = [pkgs.coreutils pkgs.findutils] ++ nativeBuildInputs;
  text = ''
    set +x
    if [[ $# -ne 1 || -z "$1" ]]; then
      echo "Usage: ${pname} OUTPUT_DIRECTORY" >&2
      exit 2
    fi
    destination=$(realpath -m -- "$1")
    if [[ -e "$destination" ]] && {
      [[ ! -d "$destination" ]] ||
        [[ -n "$(find "$destination" -mindepth 1 -print -quit)" ]];
    }; then
      echo "Output directory must be absent or empty: $destination" >&2
      exit 2
    fi
    export SYMBOLICA_LICENSE="''${SYMBOLICA_LICENSE:-''${SYMBOLICA_LICENSE_SIGNED:-}}"
    if [[ -z "$SYMBOLICA_LICENSE" ]]; then
      license_file="''${XDG_CONFIG_HOME:-''${HOME:-}/.config}/symbolica/license"
      if [[ -r "$license_file" ]]; then
        SYMBOLICA_LICENSE=$(< "$license_file")
      fi
    fi
    if [[ -z "$SYMBOLICA_LICENSE" ]]; then
      echo "Missing SYMBOLICA_LICENSE; export it or configure symbolica/license" >&2
      exit 1
    fi
    umask 077
    scratch=$(mktemp -d -t ${pname}.XXXXXXXX)
    trap 'rm -rf -- "$scratch"' EXIT
    trap 'exit 130' INT
    trap 'exit 143' TERM
    unset PYTHONHOME PYTHONPATH VIRTUAL_ENV CONDA_PREFIX
    export HOME="$scratch/home" XDG_CACHE_HOME="$scratch/cache"
    export XDG_CONFIG_HOME="$scratch/config" XDG_DATA_HOME="$scratch/data"
    export TMPDIR="$scratch/tmp" out="$scratch/result"
    export TMP="$TMPDIR" TEMP="$TMPDIR" TEMPDIR="$TMPDIR"
    export GAMMALOOP_WORKSPACE_ROOT="$scratch/workspace"
    export NEXTEST_WORKSPACE_ROOT="$GAMMALOOP_WORKSPACE_ROOT"
    export INSTA_WORKSPACE_ROOT="$GAMMALOOP_WORKSPACE_ROOT"
    mkdir -p "$out" "$HOME" "$XDG_CACHE_HOME" "$XDG_CONFIG_HOME" "$XDG_DATA_HOME" "$TMPDIR"
    ${lib.optionalString (src != null) ''
      cp -R ${src} "$GAMMALOOP_WORKSPACE_ROOT"
      chmod -R u+w "$GAMMALOOP_WORKSPACE_ROOT"
      cd "$GAMMALOOP_WORKSPACE_ROOT"
    ''}
    ${lib.toShellVars environment}
    ${lib.optionalString (environment != {}) "export ${lib.concatStringsSep " " (builtins.attrNames environment)}"}
    ${postPatch}
    (
      ${buildPhaseCargoCommand}
    )
    mkdir -p -- "$destination"
    cp -R "$out"/. "$destination"/
  '';
}
