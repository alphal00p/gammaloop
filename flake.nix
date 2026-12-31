{
  description = "Gammaloop";

  # Substitute what NixCI has already built instead of building it again.
  # Reading from this cache needs a token in your netrc as well, and Nix asks
  # before it trusts these settings; see CONTRIBUTING.typ.
  nixConfig = {
    extra-substituters = ["https://cache.nix-ci.com"];
    extra-trusted-public-keys = ["nix-ci:g3xV5BDTLtIBZr/A00IU1x0EtKKlb7YLgBN2SgYgM6A="];
  };

  inputs = {
    nixpkgs.url = "github:NixOS/nixpkgs/nixpkgs-unstable";

    # Keep generated documentation assets stable across general Nixpkgs updates.
    nixpkgs-docs.url = "github:NixOS/nixpkgs/1559d3daa3ecc813a650b79375ea61b6741b8746";

    crane = {
      url = "github:ipetkov/crane";
    };

    cargo-dyndrv = {
      url = "github:lcnbr/cargo-dyndrv/a3a987c096f3b3f6c75717174f9367450f532a7e";
      flake = false;
    };

    # Refresh deliberately with `just ci-cache-base REVISION` after a green run.
    ci-cache-base = {
      url = "github:alphal00p/gammaloop/9935a2b52d047daf5bbe6616c798fa07e364da6a";
      flake = false;
    };

    fenix = {
      url = "github:nix-community/fenix";
      inputs.nixpkgs.follows = "nixpkgs";
      inputs.rust-analyzer-src.follows = "";
    };

    flake-utils.url = "github:numtide/flake-utils";
  };

  outputs = {
    self,
    nixpkgs,
    nixpkgs-docs,
    crane,
    fenix,
    flake-utils,
    ...
  }: let
    # Nixpkgs unstable no longer supports x86_64-darwin, so exposing that
    # system makes `nix flake show` fail before NixCI can list jobs.
    supportedSystems = [
      "x86_64-linux"
      "aarch64-linux"
      "aarch64-darwin"
    ];
  in
    flake-utils.lib.eachSystem supportedSystems (system: let
      pkgs = nixpkgs.legacyPackages.${system};
      docsPkgs = nixpkgs-docs.legacyPackages.${system};
      inherit (pkgs) lib;

      # NixCI memoizes successful top-level derivations across commits without
      # re-realizing their closures. Keep publication stable so an unchanged
      # commit does not restore and upload the same compilation artifacts again.
      nixCiArtifactBarrier = name: artifact:
        pkgs.runCommand "nix-ci-artifact-barrier-${name}" {
          passthru = {inherit artifact;};
        } ''
          ln -s ${artifact} "$out"
        '';

      baseCraneLib = crane.mkLib pkgs;
      stableToolchain = fenix.packages.${system}.stable;

      ciToolchain = stableToolchain.withComponents [
        "cargo"
        "clippy"
        "llvm-tools"
        "rust-std"
        "rustc"
        "rustfmt"
      ];

      craneLib =
        baseCraneLib.overrideToolchain
        ciToolchain;

      wasmTarget = "wasm32-unknown-unknown";

      wasmToolchain = fenix.packages.${system}.combine [
        (stableToolchain.withComponents [
          "cargo"
          "rust-std"
          "rustc"
        ])
        fenix.packages.${system}.targets.${wasmTarget}.stable.rust-std
      ];

      wasmCraneLib =
        baseCraneLib.overrideToolchain
        wasmToolchain;

      workspace = import ./nix/rust-workspace.nix {
        inherit self pkgs docsPkgs craneLib wasmCraneLib ciToolchain wasmTarget system nixCiArtifactBarrier;
        workspaceRoot = ./.;
        incrementalBaselineRoot = /. + builtins.unsafeDiscardStringContext self.inputs.ci-cache-base.outPath;
      };
      requestedTestProfile = builtins.getEnv "GAMMALOOP_NIX_TEST_PROFILE";
      notebookWasmToolchain = fenix.packages.${system}.combine [
        ciToolchain
        fenix.packages.${system}.targets.wasm32-unknown-emscripten.stable.rust-std
      ];
      notebookWasm = import ./nix/notebook-wasm.nix {
        inherit pkgs docsPkgs craneLib workspace;
        toolchain = notebookWasmToolchain;
        workspaceRoot = ./.;
      };
      testWorkspace =
        if requestedTestProfile == "" || requestedTestProfile == workspace.ciCargoProfile
        then workspace
        else
          import ./nix/rust-workspace.nix {
            inherit self pkgs docsPkgs craneLib wasmCraneLib ciToolchain wasmTarget system nixCiArtifactBarrier;
            workspaceRoot = ./.;
            testCargoProfile = requestedTestProfile;
            incrementalBaselineRoot = /. + builtins.unsafeDiscardStringContext self.inputs.ci-cache-base.outPath;
          };
      development = import ./nix/development.nix {
        inherit pkgs craneLib workspace;
        workspaceRoot = ./.;
      };
      notebookHostFor = preparedWheelArtifact: import ./nix/development.nix {
        inherit pkgs craneLib workspace preparedWheelArtifact;
        workspaceRoot = ./.;
        injectWheelDataDirectory = false;
        spec = {
          package = "alphal00p-notebook-host";
          profile = "ci-optim";
        };
      };
      notebookHost = notebookHostFor (
        if system == "x86_64-linux" then workspace.dyndrvCiNotebookLibrary else null
      );
      developmentTools = import ./nix/development-tools.nix {inherit pkgs;};
      developmentDispatchPython = pkgs.python313.withPackages (ps: [ps.tomli-w]);
      developmentDispatchTools = [
        developmentDispatchPython
        developmentTools
        ciToolchain
        pkgs.git
        pkgs.jujutsu
        pkgs.just
        pkgs.gnugrep
        pkgs.gnused
        pkgs.shellcheck
      ];
      developmentPythonTools = pkgs.buildEnv {
        name = "gammaloop-development-python-tools";
        paths = [
          pkgs.python313
          pkgs.uv
          pkgs.maturin
          ciToolchain
        ];
      };
      developmentDispatchSource = lib.fileset.toSource {
        root = ./.;
        fileset = lib.fileset.unions [
          ./.config/build-profile
          ./gammaloop
          ./justfile
          ./just/ci.just
          ./just/tests.just
          ./just/drawing.just
          ./crates/linnet/Justfile
          ./crates/linnet-render-py/Cargo.toml
          ./crates/spynso3/Cargo.toml
          ./crates/linnet-render-py/data.json
          ./crates/linnet-render-py/fonts/STIXTwoMath-Regular.woff2
          ./crates/linnet-render-py/fonts/STIX-Two-OFL.txt
          ./tydenso/Justfile
          ./scripts/develop.sh
          ./scripts/develop_nix.sh
          ./scripts/develop_cache.sh
          ./scripts/develop_dyndrv.sh
          ./scripts/with_dev_env.sh
          ./scripts/python_wheel.py
          ./scripts/cache_publication.py
          ./nix/browser-check.py
          ./.github/scripts/run-nix-ci-check.sh
          ./.github/scripts/export-test-timings.py
          ./.github/scripts/test_export_test_timings.py
          ./.github/workflows/nix.yml
          ./.github/workflows/docs-pages.yml
          ./.github/scripts/test_cache_publication.py
          ./.github/scripts/test_develop.py
          ./.github/scripts/test_dyndrv_extensions.py
          ./.github/scripts/test_dyndrv_integration.py
          ./.github/scripts/test_python_wheel.py
          ./.github/scripts/test_nix_crate_runner.py
        ];
      };
      developmentDispatchCheck =
        pkgs.runCommand "development-dispatch-check"
        {
          nativeBuildInputs = developmentDispatchTools;
        }
        ''
          python3 ${developmentDispatchSource}/.github/scripts/test_develop.py
          python3 ${developmentDispatchSource}/.github/scripts/test_python_wheel.py
          python3 ${developmentDispatchSource}/.github/scripts/test_cache_publication.py
          python3 ${developmentDispatchSource}/.github/scripts/test_nix_crate_runner.py BrowserSelectionTests
          python3 ${developmentDispatchSource}/.github/scripts/test_export_test_timings.py
          (
            cd ${developmentDispatchSource}
            shellcheck scripts/develop*.sh scripts/with_dev_env.sh .github/scripts/run-nix-ci-check.sh
          )
          test -e ${workspace.allChecks.gammaloop-guppy-workspace-graph}
          mkdir -p "$out"
        '';
      inherit
        (workspace)
        docsTypst
        docsFontPath
        linnetPython
        alphal00pDocsCargoArtifacts
        alphal00pDocsPages
        alphal00pDocsSnapshotFixture
        allChecks
        hestiaChecks
        mainTestChecks
        validationTestChecks
        gammaloop-cli
        clinnet-cli
        gammaloop-python-module
        nextestUfoPython
        osMassReferenceLauncher
        symbolicaRenderData
        nixCiConfiguration
        guppyWorkspaceGraphJson
        linnest-wasm
        linnestWasmCargoArtifacts
        cargoArtifacts
        cargoCheckArtifacts
        ciCompilerState
        gammaloopApiPackageArtifacts
        workspaceBuildArtifacts
        nixCiPassed
        cranePackageDependencyOutputs
        cranePackageOutputs
        craneTestDependencyOutputs
        craneTestBinaryPackageOutputs
        nextestContextualTestOutputs
        nextestCrateChecks
        impureCheckRunnerPackages
        commonArgs
        workspaceTestSrc
        nixCc
        nixCxx
        cargoLinkerVar
        runtimeLibPath
        ;

      rscls = pkgs.rustPlatform.buildRustPackage rec {
        pname = "rscls";
        version = "0.2.3";
        src = pkgs.fetchCrate {
          inherit pname version;
          sha256 = "sha256-tahAhWCjhIVjbJ1NzrtiHBwGb/FBmUdK4XP9VlSPqh0=";
        };
        cargoHash = "sha256-JikjBTFeDh4XHBm57yiorsCwZhKikz0aiWNOTaMn0Vo=";
      };

      devShellPackages = with pkgs;
        [
          tdf
          cargo-flamegraph
          yaml-language-server
          just
          gitMinimal
          jujutsu
          dot-language-server
          cargo-insta
          cargo-udeps
          cargo-machete
          openssl
          pyright
          gmp
          mpfr
          libmpc
          form
          gnum4
          nickel
          nls
          docsTypst
          # One environment rather than separate Python packages: their setup
          # hook would put this Python's `_sysconfigdata` on PYTHONPATH, where
          # any other interpreter, e.g. a uv-managed Python, would read it.
          (linnetPython.withPackages (ps: [ps.virtualenv]))
          docsPkgs.roboto
          docsPkgs.hanken-grotesk
          cargo-nextest
          pkg-config
          cargo-deny
          cargo-edit
          cargo-guppy
          cargo-hakari
          cargo-watch
          bacon
          jq
          gfortran
          gcc
          rust-script
          uv
          graphviz
          mupdf
          tinymist
          typstyle
          poppler-utils
          rust-analyzer
          maturin
        ]
        ++ lib.optionals (!pkgs.stdenv.hostPlatform.isDarwin) [
          valgrind
        ];

      mkDevShell = craneLibForShell: extraPackages: rustFlags:
        craneLibForShell.devShell ({
            # checks = self.checks.${system};

            RUST_SRC_PATH = "${pkgs.rustPlatform.rustLibSrc}";
            GLIBC_TUNABLES = "glibc.rtld.optional_static_tls=10000";
            TYPST_FONT_PATHS = docsFontPath;
            # `typst.withPackages` injects this only into its executable wrapper.
            # The persistent Rust renderer and typst-py need the same package tree directly.
            TYPST_PACKAGE_CACHE_PATH = "${docsTypst}/lib/typst/packages";
            shellHook = ''
              export SYMBOLICA_DATA_DIRECTORY="${symbolicaRenderData}''${SYMBOLICA_DATA_DIRECTORY:+:$SYMBOLICA_DATA_DIRECTORY}"
            '';

            CC = nixCc;
            CXX = nixCxx;
            "${cargoLinkerVar}" = nixCc;

            LD_LIBRARY_PATH = runtimeLibPath;
            DYLD_LIBRARY_PATH = runtimeLibPath;

            # shellHook = ''
            #   export CC="${nixCc}"
            #   export CXX="${nixCxx}"
            #   export ${cargoLinkerVar}="${nixCc}"
            # '';

            packages = devShellPackages ++ extraPackages;
          }
          // lib.optionalAttrs (rustFlags != null) {
            RUSTFLAGS = rustFlags;
          });
      allNonLicensedChecks =
        (builtins.removeAttrs allChecks workspace.licensedCheckNames)
        // {gammaloop-guppy-workspace-graph = developmentDispatchCheck;};
      extraCheckNames = [
        "alphal00p-docs-watch"
        "gammaloop"
        "gammaloop-check"
        "gammaloop-doc"
        "gammaloop-nextest-binaries"
        "linnest-wasm"
      ];
      # Aggregate runners stay in legacyPackages so nix-ci-eval only walks
      # scheduled CI checks while `nix run .#nix-ci-check-gammaloop-nextest`
      # still resolves automatically.
      aggregateImpureCheckRunnerNames = [
        "nix-ci-check-gammaloop-nextest"
        "nix-ci-check-gammaloop-nextest-integration"
      ];
      cranePackageOutputsSet =
        {
          "crane-ci-prebuild" = cargoArtifacts;
          cargoArtifacts = nixCiArtifactBarrier "cargo-artifacts" cargoArtifacts;
          cargoCheckArtifacts = nixCiArtifactBarrier "cargo-check-artifacts" cargoCheckArtifacts;
          gammaloopApiPackageArtifacts =
            nixCiArtifactBarrier "gammaloop-api-package-artifacts" gammaloopApiPackageArtifacts;
        }
        // cranePackageDependencyOutputs
        // cranePackageOutputs
        // craneTestDependencyOutputs
        // craneTestBinaryPackageOutputs
        // nextestContextualTestOutputs;
    in {
      lib.cachePublication =
        (import ./nix/ci.nix {
          inherit system;
          workspaceGraph = builtins.fromJSON (builtins.readFile ./nix/ci-workspace-graph.json);
        }).publication;
      # Keep only CI-scheduled checks at top-level `checks.${system}` so
      # nix-ci-eval does not evaluate unscheduled checks on every push.
      # `hydraJobs` and `hydraJobsMain` still come from `allChecks` directly,
      # and non-scheduled checks remain buildable via `legacyPackages.${system}`.
      checks = builtins.removeAttrs allNonLicensedChecks extraCheckNames;

      hydraJobs = hestiaChecks;

      hydraJobsMain = mainTestChecks;

      # Scheduled validations outside the main push matrix; see docs/architecture/ci.typ.
      hydraJobsValidation = validationTestChecks;

      # Keep `packages.${system}` focused on user-facing CLIs, CI `onlyBuild`
      # jobs, and workflow/docs-referenced outputs so `nix-ci-eval` avoids
      # evaluating 240+ dev-only and legacy Crane attributes on x86_64-linux.
      packages =
        {
          default = gammaloop-cli;
          clinnet = clinnet-cli;
          gammaloop = gammaloop-cli;
          inherit clinnet-cli;
          "gammaloop-python-module" = nixCiArtifactBarrier "gammaloop-python-module" gammaloop-python-module;
          "gammaloop-ufo-python-runtime" = nextestUfoPython;
          "gammaloop-render-data" = symbolicaRenderData;
          "alphal00p-docs-typst-examples" = workspace.docsTypstExamples;
          "alphal00p-docs-pages" = alphal00pDocsPages;
          "alphal00p-docs-snapshot-fixture" = alphal00pDocsSnapshotFixture;
          "alphal00p-docs-publication" = workspace.alphal00pDocsPublication;
          "notebook-wasm-wheel" = notebookWasm.notebookWasmWheel;
          "notebook-ufo-wheel" = workspace.notebookUfoWheel;
          "notebook-host-wheel" = notebookHost.wheel;
          "test-notebook-examples" = import ./nix/notebook-tests.nix {
            inherit pkgs;
            alphal00pDocsNotebooks = workspace.alphal00pDocsNotebooks;
            notebookWasmWheel = notebookWasm.notebookWasmWheel;
            notebookUfoWheel = workspace.notebookUfoWheel;
          };
          inherit linnest-wasm;
          linnestWasmCargoArtifacts =
            nixCiArtifactBarrier "linnest-wasm-cargo-artifacts" linnestWasmCargoArtifacts;
          "nix-ci-passed" = nixCiPassed;
        }
        // lib.optionalAttrs (system != "x86_64-linux") (
          {
            "alphal00p-docs-cargo-artifacts" = alphal00pDocsCargoArtifacts;
          }
          // cranePackageOutputsSet
        )
        // lib.optionalAttrs (system == "x86_64-linux") {
          "dyndrv-ci-shared-units" = workspace.dyndrvCiSharedUnits;
        }
        // builtins.removeAttrs impureCheckRunnerPackages aggregateImpureCheckRunnerNames;

      # Internal, local-dev, and legacy Crane outputs live in `legacyPackages`
      # so `nix build .#<name>` and `nix run .#<name>` keep resolving them
      # without forcing `nix-ci-eval` to evaluate them on every push.
      legacyPackages =
        {
          development-tools = developmentTools;
          development-python-tools = developmentPythonTools;
          "alphal00p-docs-svg-assets" = workspace.docsSvgAssets;
          "alphal00p-docs-notebooks" = workspace.alphal00pDocsNotebooks;
          "alphal00p-docs-cells" = workspace.alphal00pDocsCells;
          "test-documentation-cells" = workspace.alphal00pDocsCellsTest;
          "profile-notebook-startup" = workspace.alphal00pDocsNotebookProfile;
          "notebook-wasm-toolchain" = notebookWasmToolchain;
          "notebook-wasm-deps" = notebookWasm.notebookWasmDeps;
          "notebook-performance-dependencies" = workspace.notebookPerformancePython;
          "test-native-notebook-examples" = workspace.alphal00pDocsNativeNotebooks;
          "ci-workspace-graph-json" = guppyWorkspaceGraphJson;
          "nix-ci-config" = nixCiConfiguration;
          ci-compiler-state = ciCompilerState;
          inherit workspaceBuildArtifacts;
          alphal00p-docs-watch = allNonLicensedChecks.alphal00p-docs-watch;
          gammaloop-check = allNonLicensedChecks.gammaloop-check;
          gammaloop-doc = allNonLicensedChecks.gammaloop-doc;
          gammaloop-nextest-binaries = allNonLicensedChecks.gammaloop-nextest-binaries;
          linnest-wasm-check = allNonLicensedChecks.linnest-wasm;
        }
        // lib.genAttrs aggregateImpureCheckRunnerNames (name: impureCheckRunnerPackages.${name})
        // lib.optionalAttrs (system == "x86_64-linux") (
          {
            "dyndrv-ci-gammaloop" = workspace.dyndrvCiCli;
            "dyndrv-ci-gammaloop-python-module" = workspace.dyndrvCiPythonModule;
            "dyndrv-ci-notebook-host-wheel" = (notebookHostFor workspace.dyndrvCiNotebookLibrary).wheel;
            "dyndrv-ci-graph-json" = workspace.dyndrvCiGraphJson;
            "gammaloop-os-mass-reference-runtime" = osMassReferenceLauncher;
          }
          // lib.mapAttrs' (group: value: lib.nameValuePair "dyndrv-ci-nextest-binaries-${group}" value.archives) workspace.dyndrvNextestGroups
          // lib.mapAttrs' (group: value: lib.nameValuePair "dyndrv-ci-nextest-${group}" value.runner) workspace.dyndrvNextestGroups
          // cranePackageOutputsSet
        )
        // testWorkspace.nextestCrateChecks
        // lib.mapAttrs' (name: value: lib.nameValuePair "development-${name}" value) development
        // lib.optionalAttrs (!pkgs.stdenv.hostPlatform.isDarwin) {
          gammaloop-llvm-coverage = craneLib.cargoLlvmCov (commonArgs
            // {
              src = workspaceTestSrc;
              inherit cargoArtifacts;
              nativeBuildInputs = (commonArgs.nativeBuildInputs or []) ++ [pkgs.form];
            });
        };

      apps = {
        development-tests = flake-utils.lib.mkApp {
          drv = pkgs.writeShellApplication {
            name = "gammaloop-development-tests";
            runtimeInputs = developmentDispatchTools;
            text = ''
              python3 .github/scripts/test_develop.py "$@"
              python3 .github/scripts/test_python_wheel.py "$@"
              python3 .github/scripts/test_cache_publication.py "$@"
              python3 .github/scripts/test_nix_crate_runner.py BrowserSelectionTests "$@"
              python3 .github/scripts/test_export_test_timings.py "$@"
              shellcheck scripts/develop*.sh scripts/with_dev_env.sh .github/scripts/run-nix-ci-check.sh
            '';
          };
        };
        ci-report = flake-utils.lib.mkApp {
          drv = pkgs.writeShellApplication {
            name = "ci-report";
            runtimeInputs = [pkgs.nodejs];
            text = ''exec node ${./.github/scripts/ci-report.mjs} "$@"'';
          };
        };
        default = flake-utils.lib.mkApp {
          drv = gammaloop-cli;
          exePath = "/bin/gammaloop";
        };
        gammaloop = flake-utils.lib.mkApp {
          drv = gammaloop-cli;
          exePath = "/bin/gammaloop";
        };
        clinnet = flake-utils.lib.mkApp {
          drv = clinnet-cli;
          exePath = "/bin/linnet";
        };
        linnet = flake-utils.lib.mkApp {
          drv = clinnet-cli;
          exePath = "/bin/linnet";
        };
      };

      devShells = {
        default = mkDevShell craneLib [clinnet-cli] commonArgs.RUSTFLAGS;
        full = mkDevShell craneLib [clinnet-cli rscls] commonArgs.RUSTFLAGS;
        clinnet = mkDevShell craneLib [clinnet-cli] commonArgs.RUSTFLAGS;
        # The native development shell deliberately does not pull every target
        # standard library. Use this shell for Tydenso and other Wasm builds.
        wasm = mkDevShell wasmCraneLib [clinnet-cli pkgs.binaryen] null;
      };
    });
}
