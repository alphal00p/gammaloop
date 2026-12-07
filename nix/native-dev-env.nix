# Standalone entry point. Only the lockfile and the native linker policy are
# needed to evaluate this environment from an ordinary working directory.
let
  lock = builtins.fromJSON (builtins.readFile ../flake.lock);
  input = name: (builtins.fetchTree lock.nodes.${lock.nodes.${lock.root}.inputs.${name}}.locked).outPath;
  pkgs = import (input "nixpkgs") {
    system = builtins.currentSystem;
    config = {};
    overlays = [];
  };
  inherit (pkgs) lib;
  inherit (import ./native-linker.nix {inherit pkgs;}) cargoLinkerVar nixCc nixCxx rustFlags;
  fenix = import (input "fenix") {inherit pkgs;};
  toolchain = fenix.stable.withComponents [
    "cargo"
    "clippy"
    "llvm-tools"
    "rust-analyzer"
    "rust-src"
    "rust-std"
    "rustc"
    "rustfmt"
  ];
  libraries = with pkgs; [python313 gmp mpfr libmpc openssl];
  tools = with pkgs;
    [
      toolchain
      bash
      cargo-guppy
      cargo-hakari
      cargo-nextest
      coreutils
      diffutils
      findutils
      form
      gcc
      git
      gnugrep
      gnum4
      gnumake
      gnused
      gnutar
      gzip
      jq
      jujutsu
      just
      maturin
      pkg-config
      python313
      ruff
      shellcheck
      uv
    ]
    ++ lib.optional stdenv.hostPlatform.isLinux mold
    ++ lib.optional stdenv.hostPlatform.isDarwin darwin.cctools;
  runtimeLibPath = lib.makeLibraryPath (libraries ++ [pkgs.stdenv.cc.cc.lib]);
in
  pkgs.runCommand "gammaloop-native-dev-env" {
    nativeBuildInputs = tools;
    buildInputs =
      libraries
      ++ [pkgs.gmp.dev pkgs.mpfr.dev]
      ++ lib.optional pkgs.stdenv.hostPlatform.isDarwin pkgs.libiconv;
    NIX_NO_SELF_RPATH = "1";
    CC = nixCc;
    CXX = nixCxx;
    "${cargoLinkerVar}" = nixCc;
    RUSTFLAGS = rustFlags;
  } ''
    mkdir -p "$out"
    {
      # Emit the compiler setup hooks' exported variables, plus the explicitly
      # selected tools. Keep the invoking shell's home, Cargo cache and license.
      for name in "''${!NIX_@}" CC CXX ${cargoLinkerVar} RUSTFLAGS PKG_CONFIG_PATH PKG_CONFIG_FOR_BUILD; do
        case "$name" in
          NIX_CFLAGS_COMPILE*|NIX_LDFLAGS*|NIX_CC*|NIX_BINTOOLS*|NIX_HARDENING_ENABLE*|NIX_PKG_CONFIG_WRAPPER*|CC|CXX|${cargoLinkerVar}|RUSTFLAGS|PKG_CONFIG_*)
            declare -px "$name" 2>/dev/null || true ;;
        esac
      done
      printf '%s\n' 'export PATH=${lib.makeBinPath tools}:"$PATH"'
      printf '%s\n' 'export LD_LIBRARY_PATH=${runtimeLibPath}''${LD_LIBRARY_PATH:+:"$LD_LIBRARY_PATH"}'
      printf '%s\n' 'export DYLD_LIBRARY_PATH=${runtimeLibPath}''${DYLD_LIBRARY_PATH:+:"$DYLD_LIBRARY_PATH"}'
    } > "$out/activate"
  ''
