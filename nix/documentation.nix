{
  self,
  pkgs,
  docsPkgs,
  craneLib,
  workspaceRoot,
  productionCargoSources,
  ownTestSources,
  localCargoPatchSources,
  nonCargoBuildSources,
  symbolicaRenderData,
  staticDocs,
  cargoVendorDir,
  ciArgs,
  ciCargoProfile,
  nativeCargoArtifacts,
  notebookCargoArtifacts,
  dummyCargoTarget,
  normalizeWorkspaceHackBuildScriptTimestampScript,
  stripSelectedWorkspaceCargoArtifactsScript,
  workspacePackageSrcFor,
  workspaceMissingCargoTargetsScript,
  workspaceAnchorCargoTomlFor,
  workspacePrebuildDependencyPackages,
  workspacePrebuildPackage,
  workspacePrebuildPackageDir,
  craneCiFeaturesFor,
}:
let
  inherit (pkgs) lib;
  mkCargoRuntime = import ./cargo-runtime.nix { inherit pkgs craneLib; };
  mkNativeCiRuntime = import ./native-ci-runtime.nix { inherit pkgs; };
  docsCargoProfile = ciCargoProfile;
  documentationRevision = self.dirtyRev or (self.rev or (self.narHash or "local"));
  # The documentation builder accepts a legacy vX.Y.Z snapshot tag only when it
  # matches the gammaloop distribution, which takes its version from gammaloop-api.
  gammaloopSnapshotTag = "v${
    (builtins.fromTOML (builtins.readFile (workspaceRoot + "/crates/gammaloop-api/Cargo.toml")))
    .package.version
  }";
  typst015 =
    assert lib.assertMsg (docsPkgs.typst.version == "0.15.1")
      "the documentation build requires Typst 0.15.1, but the documentation package set provides ${docsPkgs.typst.version}";
    docsPkgs.typst;

  docsTypst = typst015.withPackages (
    typstPackages: with typstPackages; [
      cetz_0_5_1
      mitex_0_2_6
      parsely_0_1_0
      parsely_0_1_1
      tidy_0_4_3
    ]
  );

  linnetPython = docsPkgs.python313;

  # Match the islands runtime used by the published notebooks. Keep this
  # exporter independent of the native Cargo producer and the browser wheel.
  # Python 3.14 can read the Zstandard-compressed browser wheel metadata.
  notebookMarimo =
    python:
    python.marimo.overridePythonAttrs (old: {
      version = "0.25.1";
      src = docsPkgs.fetchPypi {
        pname = "marimo";
        version = "0.25.1";
        hash = "sha256-k02yzrbCuMmuNRSnoi5rIuz1T6vqC2E4rtGYD48VNv8=";
      };
      # Upstream's uv tool run downloads a generic Linux Ruff wheel, which
      # cannot run on NixOS. Keep its import-graph protocol and arguments, but
      # use the Nix-built Ruff pinned by nixpkgs-docs (0.15.22).
      patches = (old.patches or [ ]) ++ [ ./marimo-local-ruff.patch ];
      postPatch = (old.postPatch or "") + ''
        substituteInPlace marimo/_export/local_modules.py \
          --replace-fail '@ruff@' '${lib.getExe docsPkgs.ruff}'
      '';
    });
  # Keep the upstream islands bundle and worker together. Preloading uses
  # Pyodide's package API; it does not remove runtime packages or wheel features.
  notebookRuntimeSource = lib.fileset.toSource {
    root = workspaceRoot;
    fileset = lib.fileset.unions [
      (workspaceRoot + "/crates/linnet-py/examples/prepare_runtime.py")
      (workspaceRoot + "/crates/linnet-py/examples/native-loader.js")
    ];
  };
  notebookRuntimeLock = ./notebook-runtime-lock.json;
  notebookStdlib = pkgs.fetchurl {
    url = "https://cdn.jsdelivr.net/pyodide/v314.0.0/full/python_stdlib.zip";
    hash = "sha256-EhXNI5onDBOj7LGoTIS3syQbr36n9UYV8A15/2nIJ4c=";
  };
  notebookRuntimePackages = (builtins.fromJSON (builtins.readFile notebookRuntimeLock)).packages;
  notebookRuntimeClosure = builtins.genericClosure {
    startSet = map (key: { inherit key; }) [
      "micropip"
      "msgspec"
      "marimo-base"
      "markdown"
      "pymdown-extensions"
      "narwhals"
      "packaging"
      "pygments"
      "pyodide-http"
      "anywidget"
      "ipython"
      "numpy"
    ];
    operator =
      item:
      map (key: { key = lib.replaceStrings [ "_" ] [ "-" ] key; }) (
        builtins.filter
          (dep: !(builtins.elem dep [ "widgetsnbextension" "jupyterlab-widgets" ]))
          (notebookRuntimePackages.${item.key}.depends or [ ])
      );
  };
  notebookRuntimeWheels = map (
    item:
    let
      package = notebookRuntimePackages.${item.key};
    in
    pkgs.fetchurl {
      url =
        if lib.hasPrefix "https://" package.file_name then
          package.file_name
        else
          "https://cdn.jsdelivr.net/pyodide/v314.0.0/full/${package.file_name}";
      sha256 = package.sha256;
    }
  ) notebookRuntimeClosure;
  notebookIslands =
    pkgs.runCommand "notebook-islands-0.25.1"
      {
        src = pkgs.fetchurl {
          url = "https://registry.npmjs.org/@marimo-team/islands/-/islands-0.25.1.tgz";
          hash = "sha256-/gn0jSRlnujG4yUk+FxC08BfZvgprJ4N0aO2xiyRUKc=";
        };
        nativeBuildInputs = [ docsPkgs.python314 ];
      }
      ''
        tar xf "$src" package/dist
        mkdir -p "$out"
        cp -r package/dist/. "$out/"
        chmod -R u+w "$out"
        python ${notebookRuntimeSource}/crates/linnet-py/examples/prepare_runtime.py "$out" \
          ${self.packages.${pkgs.stdenv.hostPlatform.system}.notebook-wasm-wheel}/*.whl \
          ${notebookRuntimeLock} ${notebookStdlib} ${lib.escapeShellArgs (map toString notebookRuntimeWheels)}
      '';

  notebookPython = docsPkgs.python314.withPackages (python: [
    python.playwright
    (notebookMarimo python)
  ]);
  nativeNotebookPackages = python: [
    (notebookMarimo python)
    python.numpy
    python.matplotlib
    python.anywidget
  ];
  nativeNotebookPython = docsPkgs.python313.withPackages nativeNotebookPackages;
  notebookPerformancePython = docsPkgs.python313.withPackages (python:
    nativeNotebookPackages python ++ [ python.playwright python.typst ]);

  notebookSources = lib.fileset.toSource {
    root = workspaceRoot;
    fileset = lib.fileset.unions [
      (workspaceRoot + "/crates/linnet-py/examples")
      (workspaceRoot + "/crates/feynkit-py/examples")
      (lib.fileset.difference (lib.fileset.fileFilter (file: file.hasExt "py") (
        workspaceRoot + "/examples/notebooks"
      )) (workspaceRoot + "/examples/notebooks/symbolica-host"))
      (workspaceRoot + "/docs/api/python/spynso3.pyi")
      (workspaceRoot + "/assets/models/ufo/scalars")
      (workspaceRoot + "/docs/products/linnet/content/quickstart-python.typ")
    ];
  };

  alphal00pDocsNotebooks = pkgs.writeShellApplication {
    name = "alphal00p-docs-notebooks";
    runtimeInputs = [ pkgs.uv ];
    text = ''
      exec ${notebookPython}/bin/python \
        ${notebookSources}/crates/linnet-py/examples/export_wasm.py --runtime ${notebookIslands} "$@"
    '';
  };

  alphal00pDocsNotebookProfile = pkgs.writeShellApplication {
    name = "profile-notebook-startup";
    text = ''
      exec ${notebookPython}/bin/python \
        ${notebookSources}/crates/linnet-py/examples/profile_wasm.py "$@" ${pkgs.chromium}/bin/chromium
    '';
  };

  notebookUfoWheel =
    let
      packages =
        (builtins.fromTOML (builtins.readFile (workspaceRoot + "/nix/ufo-runtime/uv.lock"))).package;
      loader = lib.findFirst (package: package.name == "ufo-model-loader") null packages;
      source = pkgs.fetchurl { inherit (builtins.head loader.wheels) url hash; };
      filename = builtins.baseNameOf (builtins.head loader.wheels).url;
    in
    pkgs.runCommand "notebook-ufo-wheel-${loader.version}"
      {
        passthru = { inherit filename; };
      }
      ''
        mkdir -p "$out"
        cp ${source} "$out/${filename}"
      '';

  # Native rendering uses the invoking user's license. The portable wheels and
  # exporter are separate Nix outputs, reused across documentation edits.
  documentationCells = import ./documentation-cells.nix {
    inherit
      pkgs
      workspaceRoot
      docsTypst
      docsFontPath
      ;
    notebookWheel = self.packages.${pkgs.stdenv.hostPlatform.system}.notebook-wasm-wheel;
    linnestWasm = self.packages.${pkgs.stdenv.hostPlatform.system}.linnest-wasm;
  };

  alphal00pDocsCells = pkgs.writeShellApplication {
    name = "alphal00p-docs-cells";
    text = ''
      exec ${docsPkgs.python314}/bin/python \
        ${documentationCells.source}/scripts/prepare-documentation-cells.py \
        --bundle ${documentationCells} --runtime ${notebookIslands} --site "$1"
    '';
  };

  alphal00pDocsCellsTest = pkgs.writeShellApplication {
    name = "test-documentation-cells";
    text = ''
      if [[ $# -lt 1 || $# -gt 2 ]]; then
        echo "Usage: test-documentation-cells OUTPUT [GENERATED_SITE]" >&2
        exit 2
      fi
      ${notebookPython}/bin/python \
        ${documentationCells.source}/scripts/check-documentation-cells-browser.py \
        --bundle ${documentationCells} --runtime ${notebookIslands} \
        --chromium ${docsPkgs.chromium}/bin/chromium --output "$1"
      if [[ $# -eq 2 ]]; then
        ${notebookPython}/bin/python \
          ${documentationCells.source}/scripts/check-documentation-editors-browser.py \
          --site "$2" --output "$1/editors" --chromium ${docsPkgs.chromium}/bin/chromium
        ${notebookPython}/bin/python \
          ${documentationCells.source}/scripts/check-notebook-startup-browser.py \
          --site "$2" --output "$1/startup" --chromium ${docsPkgs.chromium}/bin/chromium
      fi
    '';
  };

  alphal00pDocsPublication = pkgs.writeShellApplication {
    name = "alphal00p-docs-publication";
    runtimeInputs = [ pkgs.coreutils ];
    text = ''
      if [[ $# -ne 1 ]]; then
        echo "Usage: alphal00p-docs-publication OUTPUT_DIRECTORY" >&2
        exit 2
      fi
      output=$(realpath -m -- "$1")
      wheels=( ${self.packages.${pkgs.stdenv.hostPlatform.system}.notebook-wasm-wheel}/*.whl )
      test "''${#wheels[@]}" -eq 1
      wheel=''${wheels[0]}
      ufo_wheel=${notebookUfoWheel}/${notebookUfoWheel.filename}
      # Reject missing or wrong-platform inputs before the licensed site render.
      ${notebookPython}/bin/python - "$wheel" "$ufo_wheel" <<'PY'
      import runpy
      import sys
      from pathlib import Path

      exporter = runpy.run_path("${notebookSources}/crates/linnet-py/examples/export_wasm.py")
      exporter["validate_notebook_wheel"](Path(sys.argv[1]))
      exporter["validate_notebook_wheel"](Path(sys.argv[2]), "ufo-model-loader")
      PY
      ${alphal00pDocsPages}/bin/alphal00p-docs-pages "$output"
      channel=latest
      if [[ "''${ALPHAL00P_DOCS_CHANNEL:-latest}" == snapshot ]]; then
        channel="snapshots/''${ALPHAL00P_DOCS_SNAPSHOT_TAG}"
      fi
      for product in linnet gammaloop spenso idenso feynkit; do
        dependencies=()
        if [[ "$product" == feynkit ]]; then
          dependencies=(--dependency-wheel "$ufo_wheel")
        fi
        ${alphal00pDocsNotebooks}/bin/alphal00p-docs-notebooks \
          --docs "$product" --wheel "$wheel" "''${dependencies[@]}" \
          --output "$output/products/$product/$channel/assets/notebooks"
      done
      ${alphal00pDocsCells}/bin/alphal00p-docs-cells "$output"
    '';
  };

  docsFontPath = "${docsPkgs.symlinkJoin {
    # One directory, since the documentation cells take a single font path.
    name = "alphal00p-docs-fonts";
    paths = [
      "${docsPkgs.roboto}/share/fonts/truetype"
      # Only the weights in `docs/assets/fonts`: the cells download every face.
      (docsPkgs.linkFarm "hanken-grotesk-title-weights" (map (weight: rec {
        name = "HankenGrotesk-${weight}.ttf";
        path = "${docsPkgs.hanken-grotesk}/share/fonts/truetype/${name}";
      }) [ "Regular" "Medium" "SemiBold" "Bold" "ExtraBold" ]))
    ];
  }}";

  docsGraphSources = map (path: workspaceRoot + "/${path}") [
    "examples/cli/aa_aa/2L/graphs/GL00.dot"
    "examples/cli/aa_aa/2L/graphs/GL08.dot"
    "examples/cli/aa_aa/3L/graphs/processes/amplitudes/aa_aa/3L/GL000.dot"
    "examples/cli/aa_aa/3L/graphs/processes/amplitudes/aa_aa/3L/GL150.dot"
    "examples/cli/aa_aa/3L/graphs/processes/amplitudes/aa_aa/3L/GL300.dot"
    "examples/cli/gg_hhh/3L/3L_graph.dot"
    "tests/resources/graphs/double_triangle.dot"
    "tests/resources/graphs/epemttbar.dot"
    "tests/resources/graphs/gghhh.dot"
    "tests/resources/graphs/qqx_aaa_pentabox_user_numerator.dot"
    "tests/resources/graphs/uv_tests/ad_ad_1L_gluon.dot"
    "tests/resources/graphs/uv_tests/epem_a_bbx.dot"
  ];

  docsTypstExamples = pkgs.runCommand "alphal00p-docs-typst-examples" {
    nativeBuildInputs = [ docsTypst ];
    TYPST_FONT_PATHS = docsFontPath;
    TYPST_PACKAGE_CACHE_PATH = "${docsTypst}/lib/typst/packages";
    src = lib.fileset.toSource {
      root = workspaceRoot;
      fileset = lib.fileset.unions [
        (workspaceRoot + "/scripts/check-docs-typst-examples.sh")
        (lib.fileset.fileFilter (file: file.hasExt "typ") (workspaceRoot + "/crates/kurvst/typst"))
        (lib.fileset.fileFilter (file: file.hasExt "typ") (workspaceRoot + "/crates/linnest/typst"))
        # Both manuals read their package version from the manifest.
        (workspaceRoot + "/crates/kurvst/typst/typst.toml")
        (workspaceRoot + "/crates/linnest/typst/typst.toml")
      ];
    };
  } ''
    cp -R "$src"/. .
    chmod -R u+w crates
    plugin=${self.packages.${pkgs.stdenv.hostPlatform.system}.linnest-wasm}
    cp "$plugin/linnest.wasm" "$plugin/ec-layout.wasm" crates/linnest/typst/
    cp "$plugin/kurvst.wasm" crates/kurvst/typst/
    bash scripts/check-docs-typst-examples.sh
    touch "$out"
  '';

  docsSvgAssets = pkgs.runCommand "alphal00p-docs-svg-assets" {
    nativeBuildInputs = [ docsTypst ];
    TYPST_FONT_PATHS = docsFontPath;
    TYPST_PACKAGE_CACHE_PATH = "${docsTypst}/lib/typst/packages";
    src = lib.fileset.toSource {
      root = workspaceRoot;
      fileset = lib.fileset.unions (docsGraphSources ++ map (path: workspaceRoot + "/${path}") [
        "scripts/render-docs-svg-assets.sh"
        "docs/assets/graph-svgs.sha256"
        "docs/assets/typst"
        "assets/embedded/drawing/templates"
        "crates/kurvst/typst/src"
        "crates/kurvst/typst/examples/knot-logo.typ"
        "crates/linnest/typst/src"
        "crates/linnest/typst/examples/play.typ"
        "crates/linnest/typst/examples/draw-raw-dot.typ"
        "docs/assets/about-local-unitarity-equation-dark.svg"
        "docs/assets/about-local-unitarity-equation-light.svg"
        "docs/assets/local-unitarity-dark.svg"
        "docs/assets/local-unitarity-light.svg"
        "docs/assets/gammaloop-construction-dark.svg"
        "docs/assets/gammaloop-construction-light.svg"
        "docs/assets/spensologo.svg"
        "assets/gammalooplogo.svg"
        "assets/gammalooplogo-dark.svg"
        "assets/gammalooplogo-light.svg"
      ]);
    };
  } ''
    cp -R "$src"/. .
    chmod -R u+w .
    plugin=${self.packages.${pkgs.stdenv.hostPlatform.system}.linnest-wasm}
    cp "$plugin/linnest.wasm" "$plugin/ec-layout.wasm" crates/linnest/typst/
    cp "$plugin/kurvst.wasm" crates/kurvst/typst/
    bash scripts/render-docs-svg-assets.sh "$out" --check
  '';

  repositoryDocumentationSources = lib.fileset.fileFilter (
    file:
    let
      name = lib.toLower file.name;
    in
    lib.any (extension: lib.hasSuffix ".${extension}" name) [
      "typ"
      "md"
      "markdown"
      "mdown"
      "mkd"
      "mdx"
      "html"
      "htm"
      "xhtml"
      "shtml"
      "rst"
      "rest"
      "adoc"
      "asciidoc"
      "org"
    ]
    || file.name == "LICENSE"
  ) workspaceRoot;

  documentationDeveloperScopePaths = lib.unique (
    map (scope: scope.path) (
      lib.concatMap (section: lib.concatMap (note: note.scope or [ ]) (section.note or [ ])) (
        (builtins.fromTOML (builtins.readFile (workspaceRoot + "/docs/developers.toml"))).section or [ ]
      )
    )
  );
  # Developer notes verify these source digests during the hermetic site
  # build, including scopes such as flake.nix that are not Cargo or prose.
  documentationDeveloperScopeSources = map (
    path: workspaceRoot + "/${path}"
  ) documentationDeveloperScopePaths;

  documentationSrc = lib.fileset.toSource {
    root = workspaceRoot;
    fileset = lib.fileset.unions (
      documentationDeveloperScopeSources
      ++ docsGraphSources
      ++ [
        productionCargoSources
        nonCargoBuildSources
        repositoryDocumentationSources
        (workspaceRoot + "/docs")
        (workspaceRoot + "/scripts/check-docs-html.py")
        (workspaceRoot + "/scripts/render-docs-svg-assets.sh")
        # The GammaLoop marks import the logo geometry from this Kurvst example.
        (workspaceRoot + "/crates/kurvst/typst/examples/knot-logo.typ")
        (workspaceRoot + "/scripts/update-docs-pages.sh")
        (workspaceRoot + "/scripts/prepare-documentation-cells.py")
        # The release and software citation notes link to these files.
        (workspaceRoot + "/.github/workflows/publish-typst.yml")
        (workspaceRoot + "/.github/workflows/release.yml")
        (workspaceRoot + "/.github/scripts/compare_crate_archives.py")
        (workspaceRoot + "/.github/scripts/compare_python_distributions.py")
        (workspaceRoot + "/.github/scripts/release_source.py")
        (workspaceRoot + "/.github/scripts/strip_workspace_hack.py")
        (workspaceRoot + "/.github/scripts/typst_packages.py")
        (workspaceRoot + "/.github/scripts/zenodo.py")
        (workspaceRoot + "/release-plz.toml")
        (workspaceRoot + "/.zenodo/backfill.json")
        (workspaceRoot + "/.zenodo/records.json")
        (workspaceRoot + "/.zenodo/citation/gammaloop-monorepo.cff")
        (workspaceRoot + "/CITATION.cff")
        (lib.fileset.fileFilter (file: file.name == "CITATION.cff") (workspaceRoot + "/crates"))
        # The SM conventions audit links to tests excluded from production sources.
        (workspaceRoot + "/crates/gammalooprs/src/processes/cross_section/gauge_sewing_tests.rs")
        (workspaceRoot + "/crates/gammalooprs/src/processes/cross_section/sewing_tests.rs")
        # Published Idenso documentation validates links to these test sources.
        (workspaceRoot + "/crates/idenso/src/color/test/form_reference.rs")
        (workspaceRoot + "/crates/idenso/src/dirac/test/form_reference.rs")
        (workspaceRoot + "/crates/idenso/src/dirac/test/mod.rs")
        (workspaceRoot + "/examples/api/python")
        (workspaceRoot + "/examples/notebooks")
        (workspaceRoot + "/examples/cli/aa_aa/3L/aa_aa_generation_timings.csv")
        (
          workspaceRoot
          + "/examples/cli/BNL/profiling/bnl_integrated_evaluator_atom_unfiltered_pre_network.sym"
        )
        (workspaceRoot + "/examples/cli/BNL/profiling/bnl_scalar_alias_captures.ansi.txt")
        (workspaceRoot + "/examples/cli/epem_a_ttxh/NNLO/graphs/GL297.dot")
        (workspaceRoot + "/examples/cli/epem_a_ttxh/NNLO/graphs/GL638.dot")
        # The on-shell counterterm note renders these integration fixtures directly.
        (workspaceRoot + "/tests/resources/graphs/local_disjoint_os_top_self_energies.dot")
        (workspaceRoot + "/tests/resources/graphs/local_nested_soft_top_self_energy.dot")
        (workspaceRoot + "/tests/resources/graphs/local_os_native_gl1_self_energy.dot")
        (workspaceRoot + "/tests/resources/graphs/local_os_native_gl2_self_energy.dot")
        (workspaceRoot + "/tests/resources/graphs/local_os_three_loop_top_self_energy.dot")
        (workspaceRoot + "/tests/resources/graphs/local_os_top_self_energy.dot")
        (workspaceRoot + "/tests/resources/graphs/local_soft_gluon_in_top_self_energy.dot")
        (workspaceRoot + "/tests/resources/graphs/paper_appendix_b1_nested_gluon_self_energy.dot")
        (workspaceRoot + "/tests/resources/graphs/massive_kite.dot")
        (workspaceRoot + "/tests/resources/graphs/raised_cut_numerator_cancellation.dot")
        (workspaceRoot + "/tests/resources/graphs/uv_tests/scalar_cubic_exact_uv_rewrite.dot")
        (workspaceRoot + "/tests/resources/graphs/uv_tests/scalar_mirrored_cubic_exact_uv_rewrite.dot")
        (workspaceRoot + "/pyproject.toml")
        (workspaceRoot + "/crates/linnet-py/python/symbolica/community/graph/__init__.pyi")
        (workspaceRoot + "/crates/linnet-py/python/symbolica/community/graph/__init__.py")
        # The package stub and one stub per HEPKit domain submodule.
        (lib.fileset.fileFilter (file: file.hasExt "pyi") (
          workspaceRoot + "/crates/feynkit-py/python/symbolica/community/hepkit"
        ))
        (workspaceRoot + "/crates/feynkit-py/python/symbolica/community/hepkit/__init__.py")
        (workspaceRoot + "/examples/notebooks/symbolica-host/python/symbolica/community/__init__.pyi")
        (
          workspaceRoot + "/examples/notebooks/symbolica-host/python/symbolica/community/tensor/__init__.pyi"
        )
        (workspaceRoot + "/examples/notebooks/symbolica-host/python/symbolica/community/graph/__init__.pyi")
        (workspaceRoot + "/crates/feynkit-py/examples/ufo_generation.py")
        (workspaceRoot + "/crates/linnet-py/examples/graph_showcase.py")
        (workspaceRoot + "/crates/linnet-py/examples/physics_render_settings.py")
        (workspaceRoot + "/crates/linnet-py/examples/layout_stream.py")
        (workspaceRoot + "/crates/linnet-py/examples/rendering_api.py")
        # The installed-wheel suite imports the notebook coverage owner.
        (workspaceRoot + "/crates/linnet-py/examples/export_wasm.py")
        (workspaceRoot + "/crates/linnet-py/tests")
        (workspaceRoot + "/crates/feynkit-py/tests")
      ]
    );
  };

  # commonCargoSources includes every TOML file under the workspace. Keep
  # documentation metadata and test fixtures out of this reusable layer.
  documentationWorkspaceBuildSrc = lib.fileset.toSource {
    root = workspaceRoot;
    fileset = lib.fileset.unions [
      (craneLib.fileset.cargoTomlAndLock workspaceRoot)
      (lib.fileset.difference (craneLib.fileset.rust workspaceRoot) ownTestSources)
      localCargoPatchSources
      (workspaceRoot + "/.cargo/config.toml")
      (lib.fileset.difference nonCargoBuildSources (
        lib.fileset.unions [
          (workspaceRoot + "/assets/gammalooplogo.svg")
          (workspaceRoot + "/assets/gammalooplogo-dark.svg")
          (workspaceRoot + "/assets/gammalooplogo-light.svg")
        ]
      ))
    ];
  };

  documentationRegistry = builtins.fromTOML (
    builtins.readFile (workspaceRoot + "/docs/products/registry.toml")
  );
  # FeynKit documents the HEPKit package front door and each domain submodule as
  # separate Python components, all exported by the `feynkit` inventory.
  feynkitPythonComponents = map (component: component.id) (
    lib.findSingle (product: product.id == "feynkit")
      (throw "the documentation registry has no FeynKit product")
      (throw "the documentation registry has several FeynKit products")
      documentationRegistry.product
  ).python_components;
  alphal00pDocsCargoTargetRoot = "target/alphal00p-docs-rustdoc";
  alphal00pDocsCargoTarget = "${alphal00pDocsCargoTargetRoot}/cargo-target-v1";
  alphal00pDocsCargoArgs = ciArgs // {
    buildType = docsCargoProfile;
    CARGO_PROFILE = docsCargoProfile;
    CARGO_TARGET_DIR = alphal00pDocsCargoTarget;
    # Symbolica 3 needs no compile-time key in either the reusable producer or
    # the documentation consumer; executable runners inherit the user's license.
  };
  alphal00pDocsRealCargoArgs = alphal00pDocsCargoArgs // {
    postPatch = normalizeWorkspaceHackBuildScriptTimestampScript + ''
      install -D -m 0644 ${documentationNativeCargoToml} ${workspacePrebuildPackageDir}/Cargo.toml
      install -D -m 0644 ${dummyCargoTarget} ${workspacePrebuildPackageDir}/src/lib.rs
      # Cargo separates build-script features from target features. Match the
      # native workspace-hack's Symbolica build dependency on the host too.
      cat >> ${workspacePrebuildPackageDir}/Cargo.toml <<'EOF'
      [build-dependencies.symbolica]
      workspace = true
      features = ["tracing_max_level_info"]
      EOF
      install -D -m 0644 ${dummyCargoTarget} ${workspacePrebuildPackageDir}/build.rs
      touch -d @0 ${workspacePrebuildPackageDir}/Cargo.toml ${workspacePrebuildPackageDir}/src/lib.rs ${workspacePrebuildPackageDir}/build.rs
      ${lib.concatMapStringsSep "\n"
        (package: ''
          cat >> crates/${package}/Cargo.toml <<'EOF'
          [dependencies.${workspacePrebuildPackage}]
          path = "../${workspacePrebuildPackage}"
          EOF
          touch -d @0 crates/${package}/Cargo.toml
        '')
        [
          "alphal00p-docs-builder"
          "alphal00p-docs-examples"
          "alphal00p-docs-python-exporter"
        ]
      }
      install -D -m 0644 ${documentationCatalogCargoToml} crates/alphal00p-docs-catalogs/Cargo.toml
      touch -d @0 crates/alphal00p-docs-catalogs/Cargo.toml
    '';
    # Cargo's vendor configuration is installed during configurePhase.
    preBuild = (alphal00pDocsCargoArgs.preBuild or "") + ''
      cargo update --offline --workspace
    '';
  };
  documentationNativeCargoToml = workspaceAnchorCargoTomlFor workspacePrebuildPackage (lib.filter (
    package:
    !lib.hasPrefix "alphal00p-docs-" package
    && package != "gammaloop-integration-tests"
    && package != "clinnet"
  ) workspacePrebuildDependencyPackages) craneCiFeaturesFor;
  # The examples build script uses neutral catalogs. Keep the native anchor
  # out of that host dependency graph until a reference exporter needs it.
  documentationCatalogCargoToml =
    let
      manifest = builtins.fromTOML (
        builtins.readFile (workspaceRoot + "/crates/alphal00p-docs-catalogs/Cargo.toml")
      );
    in
    (pkgs.formats.toml { }).generate "alphal00p-docs-catalogs-Cargo.toml" (
      manifest
      // {
        dependencies = manifest.dependencies // {
          ${workspacePrebuildPackage} = {
            path = "../${workspacePrebuildPackage}";
            optional = true;
          };
        };
        features =
          manifest.features
          // lib.genAttrs [ "gammaloop-reference" "vakint-reference" ] (
            feature: manifest.features.${feature} ++ [ "dep:${workspacePrebuildPackage}" ]
          );
      }
    );
  documentationRustComponents = lib.concatMap (
    product: product.rust_components or [ ]
  ) documentationRegistry.product;
  documentationCatalogFeatures = "gammaloop-reference,vakint-reference";
  # Products can share a Python owner (Idenso uses Spenso's binding module).
  # Prebuild the exporter's actual feature contexts once each.
  documentationPythonExporterBuildCommands =
    lib.concatMapStringsSep "\n"
      (feature: ''
        cargoWithProfile build --locked -p alphal00p-docs-python-exporter --features ${lib.escapeShellArg feature}
      '')
      (
        builtins.attrNames (
          builtins.removeAttrs
            (builtins.fromTOML (
              builtins.readFile (workspaceRoot + "/crates/alphal00p-docs-python-exporter/Cargo.toml")
            )).features
            [ "default" ]
        )
      );
  documentationRustdocBuildCommands = lib.concatMapStringsSep "\n" (
    component:
    let
      features = component.features or [ ];
      featureArgs = lib.optionalString (features != [ ]) (
        " --features ${lib.escapeShellArg (lib.concatStringsSep "," features)}"
      );
    in
    ''
      cargoWithProfile doc --locked --no-deps --no-default-features -p ${lib.escapeShellArg component.package}${featureArgs}
    ''
  ) documentationRustComponents;

  # Native Tidy/manual rendering and browser cells must use the same plugin
  # built from the current Rust source, never the checked-in WASM snapshot.
  stageDocumentationWasm = ''
    plugin=${self.packages.${pkgs.stdenv.hostPlatform.system}.linnest-wasm}
    install -D -p -m 0644 "$plugin/linnest.wasm" crates/linnest/typst/linnest.wasm
    install -D -p -m 0644 "$plugin/ec-layout.wasm" crates/linnest/typst/ec-layout.wasm
    install -D -p -m 0644 "$plugin/kurvst.wasm" crates/kurvst/typst/kurvst.wasm
  '';

  # Keep real workspace outputs keyed only by Rust and build inputs so
  # documentation-only edits reuse the complete Cargo build. End on the
  # first consumer context after the isolated exporter/Rustdoc matrix.
  alphal00pDocsCargoArtifacts = craneLib.mkCargoDerivation (
    alphal00pDocsRealCargoArgs
    // {
      # Reuse the same optimized native libraries as unit/integration tests.
      cargoArtifacts = nativeCargoArtifacts;
      doInstallCargoArtifacts = true;
      pname = "alphal00p-docs-cargo";
      src = documentationWorkspaceBuildSrc;
      # Prime content-sensitive test dependency contexts without adding
      # authored documentation to this reusable source boundary.
      postPatch = alphal00pDocsRealCargoArgs.postPatch + stageDocumentationWasm + ''
        install -D -m 0644 ${dummyCargoTarget} crates/alphal00p-docs-examples/build.rs
        install -D -m 0644 ${dummyCargoTarget} crates/alphal00p-docs-examples/src/lib.rs
      '';
      # These inherited artifacts may contain the checked-in renderer. Rebuild
      # their units once before consumers reuse the generated WASM fingerprints.
      preBuild = alphal00pDocsRealCargoArgs.preBuild + stripSelectedWorkspaceCargoArtifactsScript {
        cargoTargetDir = alphal00pDocsCargoTarget;
        packagesToStrip = [ "gammaloop-api" "clinnet" ];
      };
      buildPhaseCargoCommand = ''
        cargoWithProfile build --locked -p alphal00p-docs-catalogs --bin alphal00p-docs-catalogs
        ${documentationPythonExporterBuildCommands}
        cargoWithProfile test --locked --no-run -p alphal00p-docs-examples
        cargo clean --profile ${docsCargoProfile} -p alphal00p-docs-examples
        cargoWithProfile build --locked -p alphal00p-docs-builder
        ${documentationRustdocBuildCommands}
        cargoWithProfile build --locked -p alphal00p-docs-catalogs \
          --features ${lib.escapeShellArg documentationCatalogFeatures} \
          --bin alphal00p-docs-gammaloop-reference \
          --bin alphal00p-docs-vakint-reference
      '';
      checkPhaseCargoCommand = "";
      doCheck = false;
      installPhaseCommand = "";
    }
  );

  # Exercise the embedded Typst watcher behind its opt-in feature without
  # adding the file watcher, live server or Typst compiler to ordinary builds.
  watchArgs = ciArgs // {
    pname = "alphal00p-docs-watch";
    src = workspacePackageSrcFor "alphal00p-docs-builder";
    buildType = "docs-watch";
    CARGO_PROFILE = "docs-watch";
    cargoExtraArgs = "--locked -p alphal00p-docs-builder --features watch";
    nativeBuildInputs = (ciArgs.nativeBuildInputs or [ ]) ++ [
      docsTypst
      pkgs.roboto
      pkgs.hanken-grotesk
    ];
    TYPST_FONT_PATHS = docsFontPath;
    TYPST_PACKAGE_CACHE_PATH = "${docsTypst}/lib/typst/packages";
  };

  watchCargoArtifacts = craneLib.buildDepsOnly watchArgs;

  watchCheck = craneLib.mkCargoDerivation (
    watchArgs
    // {
      # Hestia runs this watch-feature suite without a native Crane archive
      # producer on the static backend. Keep the checks in one Cargo build.
      cargoArtifacts = if staticDocs != null then null else watchCargoArtifacts;
      doNotLinkInheritedArtifacts = true;
      doInstallCargoArtifacts = false;
      postPatch = workspaceMissingCargoTargetsScript;
      buildPhaseCargoCommand = ''
        mkdir -p "$out"
        cargoWithProfile check ${watchArgs.cargoExtraArgs} --all-targets
        cargoWithProfile test ${watchArgs.cargoExtraArgs} --lib typst_render::persistent::tests
        cargoWithProfile test ${watchArgs.cargoExtraArgs} --lib watch::tests
        cargoWithProfile test ${watchArgs.cargoExtraArgs} --lib server::tests
        cargoWithProfile clippy ${watchArgs.cargoExtraArgs} --all-targets --no-deps -- --deny warnings
      '';
      checkPhaseCargoCommand = "";
      doCheck = false;
      installPhaseCommand = "";
    }
  );

  alphal00pDocsDerivationArgs = alphal00pDocsRealCargoArgs // {
    ALPHAL00P_DOCS_SVG_ROOT = docsSvgAssets;
    cargoArtifacts = alphal00pDocsCargoArtifacts;
    src = documentationSrc;
    postPatch = alphal00pDocsRealCargoArgs.postPatch + stageDocumentationWasm;
    nativeBuildInputs = (alphal00pDocsCargoArgs.nativeBuildInputs or [ ]) ++ [
      docsTypst
      pkgs.gitMinimal
      pkgs.jujutsu
      docsPkgs.roboto
      docsPkgs.hanken-grotesk
      pkgs.uv
    ];
    TYPST_FONT_PATHS = docsFontPath;
    TYPST_PACKAGE_CACHE_PATH = "${docsTypst}/lib/typst/packages";
    ALPHAL00P_DOCS_CARGO_PROFILE = docsCargoProfile;
    SYMBOLICA_DATA_DIRECTORY = symbolicaRenderData;
    doNotLinkInheritedArtifacts = true;
    doInstallCargoArtifacts = false;
    checkPhaseCargoCommand = "";
    doCheck = false;
    installPhaseCommand = "";
  };

  alphal00pDocsInstalledWheelCommands = ''
    (
    unset SYMBOLICA_DATA_DIRECTORY
    linnet_python="$TMPDIR/alphal00p-docs-linnet-graph"
    export UV_CACHE_DIR="$TMPDIR/alphal00p-docs-uv-cache"
    export UV_OFFLINE=true
    uv venv "$linnet_python" --python "${nativeNotebookPython}/bin/python3" --system-site-packages
    # The complete Community wheel embeds its graph renderer.
    uv pip install --offline --no-deps --python "$linnet_python/bin/python" \
      ${self.packages.${pkgs.stdenv.hostPlatform.system}.notebook-host-wheel}/dist/*.whl
    # Exercise installed-wheel discovery offline with the pinned resource bytes
    # in the same package layout used by symbolica-fonts on PyPI.
    "$linnet_python/bin/python" - <<'PY'
    import os
    import shutil
    import stat
    from pathlib import Path
    from symbolica import data
    fonts = Path(data.__file__).parent / "_data/fonts"
    shutil.copytree("${symbolicaRenderData}", fonts)
    # copytree preserves immutable store directory modes; the private runtime
    # must be able to remove its copies, while leaving resource bytes untouched.
    for directory, _, _ in os.walk(fonts):
        path = Path(directory)
        path.chmod(path.stat().st_mode | stat.S_IWUSR)
    PY
    "$linnet_python/bin/python" -m unittest discover -s crates/linnet-py/tests -p 'test_*.py'
    "$linnet_python/bin/python" crates/feynkit-py/tests/installed_four_loop_showcase.py
    export MPLBACKEND=Agg
    "$linnet_python/bin/python" crates/feynkit-py/tests/installed_numerical_showcase.py \
      2>&1 | tee "$TMPDIR/native-notebook-tests.log"
    )
  '';

  alphal00pDocsValidationCommands = ''
    ${if staticDocs == null then ''
    python3 examples/notebooks/symbolica-host/sync-stubs.py --check
    cargo run --locked --profile ${docsCargoProfile} -p alphal00p-docs-catalogs --features ${lib.escapeShellArg documentationCatalogFeatures} --bin alphal00p-docs-gammaloop-reference -- --check
    cargo run --locked --profile ${docsCargoProfile} -p alphal00p-docs-catalogs --features ${lib.escapeShellArg documentationCatalogFeatures} --bin alphal00p-docs-vakint-reference -- --check
    cargo test --locked --profile ${docsCargoProfile} -p alphal00p-docs-examples
    cargo run --locked --profile ${docsCargoProfile} -p alphal00p-docs-python-exporter --features gammaloop -- gammaloop-python docs/api/python/gammaloop-python.pyi --check
    cargo run --locked --profile ${docsCargoProfile} -p alphal00p-docs-python-exporter --features linnet -- linnet-graph docs/api/python/linnet-graph.pyi --check
    cargo run --locked --profile ${docsCargoProfile} -p alphal00p-docs-python-exporter --features spenso -- spynso3 docs/api/python/spynso3.pyi --check
    cargo run --locked --profile ${docsCargoProfile} -p alphal00p-docs-python-exporter --features vakint -- vakint-community docs/api/python/vakint-community.pyi --check
    ${lib.concatMapStringsSep "\n" (component: ''
      cargo run --locked --profile ${docsCargoProfile} -p alphal00p-docs-python-exporter --features feynkit -- ${component} docs/api/python/${component}.pyi --check
    '') feynkitPythonComponents}
    cargo test --locked --profile ${docsCargoProfile} -p alphal00p-docs-python-exporter --features gammaloop
    cargo test --locked --profile ${docsCargoProfile} -p alphal00p-docs-python-exporter --features linnet
    '' else ''
      test -d ${staticDocs.notebookStubs}
      ${staticDocs.gammaloopReference} --check
      ${staticDocs.vakintReference} --check
      ${staticDocs.examples}
      ${lib.concatMapStringsSep "\n" ({ feature, component }: ''
        ${staticDocs.exporter feature} ${component} docs/api/python/${component}.pyi --check
      '') ([
        { feature = "gammaloop"; component = "gammaloop-python"; }
        { feature = "linnet"; component = "linnet-graph"; }
        { feature = "spenso"; component = "spynso3"; }
        { feature = "vakint"; component = "vakint-community"; }
      ] ++ map (component: { feature = "feynkit"; inherit component; }) feynkitPythonComponents)}
      ${staticDocs.exporterTest "gammaloop"}
      ${staticDocs.exporterTest "linnet"}
      test -d ${staticDocs.notebookClippy}
    ''}
    ${alphal00pDocsInstalledWheelCommands}
    ${docsBuilderCommand} check
  '';

  alphal00pDocsDeveloperAssertions = output: ''
    test -s "${output}/developers/architecture/documentation-improvement-plan/index.html"
    plan_page="${output}/developers/architecture/documentation-improvement-plan/index.html"
    grep -Fq 'DOC-010' "$plan_page"
    grep -Fq 'id="executive-assessment"' "$plan_page"
    grep -Fq 'href="#executive-assessment"' "$plan_page"
    grep -Fq 'documentation-improvement-plan.typ' "$plan_page"
    test "$(grep -o '<html' "$plan_page" | wc -l)" -eq 1
    test "$(grep -o '<body' "$plan_page" | wc -l)" -eq 1
    grep -Fq '"title": "Executive assessment"' "${output}/developers/search-index.json"
    grep -Fq '"href": "architecture/documentation-improvement-plan/#executive-assessment"' "${output}/developers/search-index.json"
    for product in gammaloop linnet spenso idenso vakint; do
      test -s "${output}/developers/architecture/$product-architecture/index.html"
    done
    test -s "${output}/developers/architecture/spenso-parsing-flow/index.html"
    test ! -e "${output}/developers/architecture/spenso-parsing-flow/diagram.html"
  '';

  # Keep the immutable-route render independently runnable. The latest
  # runner already validates the shared authored/generated inputs, while
  # this fixture exercises the snapshot-specific route layout and HTML.
  # The publication runner below combines both results outside Nix builders.
  mkDocsRuntime = args:
    if staticDocs == null then mkCargoRuntime args else mkNativeCiRuntime {
      inherit (args) pname src buildPhaseCargoCommand;
      disallowedRequisites = [cargoVendorDir];
      nativeBuildInputs = args.nativeBuildInputs ++ [ pkgs.bash pkgs.gnugrep pkgs.gnused ];
      postPatch = if args.src == documentationSrc then stageDocumentationWasm else "";
      environment =
        lib.optionalAttrs (args.src == documentationSrc) {
          inherit (args) ALPHAL00P_DOCS_SVG_ROOT TYPST_FONT_PATHS TYPST_PACKAGE_CACHE_PATH SYMBOLICA_DATA_DIRECTORY;
          inherit (ciArgs) LD_LIBRARY_PATH;
        }
        // lib.filterAttrs (name: _: lib.elem name ["ALPHAL00P_DOCS_GIT_COMMIT" "ALPHAL00P_DOCS_GIT_TIMESTAMP"]) args;
    };
  docsBuilderCommand = if staticDocs == null
    then "cargo run --locked --profile ${docsCargoProfile} -p alphal00p-docs-builder --"
    else staticDocs.builder;
  prepareStaticDocs = lib.optionalString (staticDocs != null) ''
    export ALPHAL00P_DOCS_CATALOG_EXPORTER=${staticDocs.catalogs}
    export ALPHAL00P_DOCS_PREBUILT_RUSTDOC=1
    cp -R ${staticDocs.rustdoc} "$TMPDIR/product-rustdoc"
    chmod -R u+w "$TMPDIR/product-rustdoc"
  '';
  docsRustdocTargetArgument = if staticDocs == null
    then lib.escapeShellArg alphal00pDocsCargoTargetRoot
    else ''"$TMPDIR/product-rustdoc"'';
  alphal00pDocsSnapshotFixture = mkDocsRuntime (
    alphal00pDocsDerivationArgs
    // {
      pname = "alphal00p-docs-snapshot-fixture";
      ALPHAL00P_DOCS_GIT_COMMIT = documentationRevision;
      ALPHAL00P_DOCS_GIT_TIMESTAMP = toString self.lastModified;
      buildPhaseCargoCommand = ''
        # Exercise stale global routes and existing product channels in the
        # single snapshot render, then remove the fixture-only files.
        mkdir -p "$out/developers" \
          "$out/.staging" \
          "$out/products/gammaloop/latest" \
          "$out/products/gammaloop/snapshots/legacy"
        printf 'removed developer route\n' > "$out/developers/removed-before-rebuild.txt"
        printf 'stale staging\n' > "$out/.staging/incomplete.txt"
        printf 'latest route\n' > "$out/products/gammaloop/latest/.note"
        printf 'product redirect\n' > "$out/products/gammaloop/index.html"
        printf 'historical snapshot\n' > "$out/products/gammaloop/snapshots/legacy/.note"
        ${prepareStaticDocs}
        ${docsBuilderCommand} \
          build \
          --product all \
          --channel snapshot \
          --snapshot-tag ${gammaloopSnapshotTag} \
          --output "$out" \
          --rustdoc-target-root ${docsRustdocTargetArgument}
        test ! -e "$out/developers/removed-before-rebuild.txt"
        test ! -e "$out/.staging"
        grep -Fq 'latest route' "$out/products/gammaloop/latest/.note"
        grep -Fq 'product redirect' "$out/products/gammaloop/index.html"
        grep -Fq 'historical snapshot' "$out/products/gammaloop/snapshots/legacy/.note"
        rm -r "$out/products/gammaloop/latest" \
          "$out/products/gammaloop/snapshots/legacy" \
          "$out/products/gammaloop/index.html"
        python3 scripts/check-docs-html.py "$out"

        for product in gammaloop linnet spenso idenso vakint feynkit; do
          test -s "$out/products/$product/snapshots/${gammaloopSnapshotTag}/.note"
        done
      '';
    }
  );

  alphal00pDocsCheck = mkDocsRuntime {
    pname = "alphal00p-docs-check";
    inherit (ciArgs) version;
    src = lib.fileset.toSource {
      root = workspaceRoot;
      fileset = workspaceRoot + "/scripts/update-docs-pages.sh";
    };
    cargoArtifacts = null;
    cargoVendorDir = null;
    nativeBuildInputs = [
      pkgs.bash
      pkgs.diffutils
      pkgs.findutils
      pkgs.gnugrep
      pkgs.python313
    ];
    buildPhaseCargoCommand = ''
      test -f ${docsTypstExamples}
      docs_first="$TMPDIR/alphal00p-docs-first"
      docs_snapshot="$TMPDIR/alphal00p-docs-snapshot"
      GITHUB_REF_NAME=main ALPHAL00P_DOCS_CHANNEL=latest ALPHAL00P_DOCS_SNAPSHOT_TAG="" \
        ${lib.getExe alphal00pDocsPages} "$docs_first"
      ${lib.getExe alphal00pDocsSnapshotFixture} "$docs_snapshot"

      docs_pages_test="$TMPDIR/alphal00p-docs-pages-test"
      mkdir -p "$docs_pages_test/products/gammaloop/snapshots/legacy"
      mkdir -p "$docs_pages_test/developers"
      mkdir -p "$docs_pages_test/libraries"
      mkdir -p "$docs_pages_test/.git"
      printf 'historical snapshot\n' > "$docs_pages_test/products/gammaloop/snapshots/legacy/.note"
      printf 'removed developer route\n' > "$docs_pages_test/developers/old.txt"
      printf 'removed library route\n' > "$docs_pages_test/libraries/old.txt"
      mv "$docs_first/search-index.json" "$TMPDIR/federated-search-index.json"
      if bash ${workspaceRoot + "/scripts/update-docs-pages.sh"} latest "$docs_first" "$docs_pages_test" \
        2> "$TMPDIR/missing-federated-search-index.err"; then
        missing_search_status=0
      else
        missing_search_status=$?
      fi
      mv "$TMPDIR/federated-search-index.json" "$docs_first/search-index.json"
      test "$missing_search_status" -ne 0
      grep -Fq 'latest build has no federated search index' \
        "$TMPDIR/missing-federated-search-index.err"
      mv "$docs_first/libraries/index.html" "$TMPDIR/libraries-index.html"
      if bash ${workspaceRoot + "/scripts/update-docs-pages.sh"} latest "$docs_first" "$docs_pages_test" \
        2> "$TMPDIR/missing-libraries-index.err"; then
        echo "Publication accepted an incomplete libraries page" >&2
        exit 1
      fi
      mv "$TMPDIR/libraries-index.html" "$docs_first/libraries/index.html"
      grep -Fq 'latest build has no libraries page' "$TMPDIR/missing-libraries-index.err"
      test -s "$docs_pages_test/libraries/old.txt"
      bash ${workspaceRoot + "/scripts/update-docs-pages.sh"} latest "$docs_first" "$docs_pages_test"
      cmp "$docs_pages_test/search-index.json" "$docs_first/search-index.json"
      cmp "$docs_pages_test/libraries/index.html" "$docs_first/libraries/index.html"
      test ! -e "$docs_pages_test/libraries/old.txt"
      test -s "$docs_pages_test/products/gammaloop/snapshots/legacy/.note"
      test ! -e "$docs_pages_test/developers/old.txt"
      test -s "$docs_pages_test/developers/architecture/gammaloop-architecture/index.html"
      test -s "$docs_pages_test/developers/architecture/documentation-improvement-plan/index.html"
      cp "$docs_pages_test/index.html" "$TMPDIR/portal-before-snapshot.html"
      cp "$docs_pages_test/libraries/index.html" "$TMPDIR/libraries-before-snapshot.html"
      cp "$docs_pages_test/developers/.note" "$TMPDIR/developers-before-snapshot.note"
      cp "$docs_pages_test/products/gammaloop/latest/.note" "$TMPDIR/latest-before-snapshot.note"
      bash ${workspaceRoot + "/scripts/update-docs-pages.sh"} snapshot "$docs_snapshot" "$docs_pages_test" ${gammaloopSnapshotTag}
      cmp "$docs_pages_test/index.html" "$TMPDIR/portal-before-snapshot.html"
      cmp "$docs_pages_test/libraries/index.html" "$TMPDIR/libraries-before-snapshot.html"
      cmp "$docs_pages_test/developers/.note" "$TMPDIR/developers-before-snapshot.note"
      cmp "$docs_pages_test/products/gammaloop/latest/.note" "$TMPDIR/latest-before-snapshot.note"
      for product in gammaloop linnet spenso idenso vakint feynkit; do
        test -s "$docs_pages_test/products/$product/snapshots/${gammaloopSnapshotTag}/.note"
      done

      mkdir -p "$out"
      cp -R "$docs_first"/. "$out"/

      test -s "$out/index.html"
      test -s "$out/libraries/index.html"
      test -e "$out/.nojekyll"
      test -s "$out/assets/site.css"
      test -s "$out/assets/site.js"
      test -s "$out/assets/local-unitarity-light.svg"
      test -s "$out/assets/local-unitarity-dark.svg"
      test -s "$out/assets/gammalooplogo-light.svg"
      test -s "$out/assets/gammalooplogo-dark.svg"
      test -s "$out/developers/.note"
      test -s "$out/developers/index.html"
      test -s "$out/developers/search-index.json"
      test -s "$out/developers/assets/site.css"
      test -s "$out/developers/assets/site.js"
      test -s "$out/developers/architecture/gammaloop-architecture/index.html"
      ${alphal00pDocsDeveloperAssertions "$out"}
      for product in gammaloop linnet spenso idenso vakint feynkit; do
        product_root="$out/products/$product"
        test -s "$product_root/index.html"
        test -s "$product_root/latest/index.html"
        test -s "$product_root/latest/.note"
        test -s "$product_root/latest/manual.pdf"
        test -s "$product_root/latest/search-index.json"
        test -s "$product_root/latest/snapshot.json"
        test -s "$product_root/latest/tutorial/index.html"
        test -s "$product_root/latest/reference/interfaces/index.html"
        test -s "$product_root/latest/version-history/index.html"
        test -s "$product_root/latest/assets/site.css"
        test -s "$product_root/latest/assets/site.js"
        test -s "$product_root/latest/assets/local-unitarity-light.svg"
        test -s "$product_root/latest/assets/local-unitarity-dark.svg"
        test -s "$product_root/latest/assets/gammalooplogo-light.svg"
        test -s "$product_root/latest/assets/gammalooplogo-dark.svg"
        test -s "$product_root/latest/reference/rust/index.html"
        test -s "$product_root/latest/reference/python/index.html"
        test -n "$(find "$product_root/latest/reference/python" \
          -mindepth 2 -maxdepth 2 -name index.html -print -quit)"
        if grep -q "Rustdoc generation was skipped" "$product_root/latest/reference/rust/index.html"; then
          echo "Missing Rustdoc for $product" >&2
          exit 1
        fi
      done
      for product in gammaloop linnet spenso idenso vakint; do
        product_root="$out/products/$product"
        test -s "$product_root/latest/manual/interfaces/index.html"
        test -s "$product_root/latest/manual/releases/index.html"
        grep -Fq 'url=../../reference/interfaces/' \
          "$product_root/latest/manual/interfaces/index.html"
        grep -Fq 'url=../../version-history/' \
          "$product_root/latest/manual/releases/index.html"
      done
      test -s "$out/products/gammaloop/latest/reference/rust/gammalooprs/index.html"
      test -s "$out/products/gammaloop/latest/reference/rust/gammaloop_api/index.html"
      test -s "$out/products/linnet/latest/reference/rust/linnet/index.html"
      test -s "$out/products/spenso/latest/reference/rust/spenso/index.html"
      test -s "$out/products/spenso/latest/reference/rust/spenso_macros/index.html"
      test -s "$out/products/spenso/latest/reference/rust/spenso_hep_lib/index.html"
      test -s "$out/products/idenso/latest/reference/rust/idenso/index.html"
      test -s "$out/products/vakint/latest/reference/rust/vakint/index.html"
      for component in feynkit feynkit_amplitude feynkit_model feynkit_ufo feynkit_kinematics feynkit_graph feynkit_generator feynkit_cff feynkit_tensor feynkit_tropical; do
        test -s "$out/products/feynkit/latest/reference/rust/$component/index.html"
      done
      for component in ${lib.escapeShellArgs feynkitPythonComponents}; do
        test -s "$out/products/feynkit/latest/reference/python/$component/index.html"
      done
      test -s "$out/products/gammaloop/latest/reference/rust/theme.css"
      for product in gammaloop linnet spenso idenso vakint feynkit; do
        cmp ${workspaceRoot + "/docs/assets/rustdoc.css"} "$out/products/$product/latest/reference/rust/theme.css"
      done
      grep -Fq 'href="../theme.css"' \
        "$out/products/gammaloop/latest/reference/rust/gammalooprs/index.html"
      grep -Fq 'class="alphal00p-rustdoc-bar"' \
        "$out/products/gammaloop/latest/reference/rust/gammalooprs/index.html"
      test -s \
        "$out/products/gammaloop/latest/reference/rust/src/gammalooprs/lib.rs.html"
      grep -Fq 'href="../../theme.css"' \
        "$out/products/gammaloop/latest/reference/rust/src/gammalooprs/lib.rs.html"
      grep -Fq 'class="alphal00p-rustdoc-bar"' \
        "$out/products/gammaloop/latest/reference/rust/src/gammalooprs/lib.rs.html"
      test -s "$out/products/linnet/latest/reference/typst/index.html"
      for typst_page in graph layout drawing templates subgraph; do
        test -s \
          "$out/products/linnet/latest/reference/typst/$typst_page/index.html"
      done
      grep -Fq '"title": "graph.build"' \
        "$out/products/linnet/latest/search-index.json"
      if grep -Fq '"title": "Parameters"' "$out/products/linnet/latest/search-index.json"; then
        echo "Unexpected Parameters entry in the Linnet search index" >&2
        exit 1
      fi
      grep -Fq 'href="../../../../gammaloop/latest/guides/kurvst/"' \
        "$out/products/linnet/latest/reference/typst/index.html"
      # The cell bundle requires the shared runtime staged by notebook export.
      ${alphal00pDocsNotebooks}/bin/alphal00p-docs-notebooks \
        --docs linnet --wheel ${notebookIslands}/wheels/symbolica-*.whl \
        --output "$out/products/linnet/latest/assets/notebooks"
      # Notebook controls share the published editor and timing integration.
      ${alphal00pDocsCells}/bin/alphal00p-docs-cells "$out"
      ${
        self.packages.${pkgs.stdenv.hostPlatform.system}.test-notebook-examples
      }/bin/test-notebook-examples \
        "$out/notebook-tests" "$out"
    '';
  };

  alphal00pDocsNativeNotebooks = mkDocsRuntime (
    alphal00pDocsDerivationArgs
    // {
      pname = "test-native-notebook-examples";
      cargoArtifacts = notebookCargoArtifacts;
      buildPhaseCargoCommand = ''
        ${alphal00pDocsInstalledWheelCommands}
        ${if staticDocs == null then ''
          cargo clippy --offline --locked --profile ${docsCargoProfile} \
            -p feynkit-py --features oneloop --lib -- --deny warnings
        '' else ''
          test -d ${staticDocs.notebookClippy}
        ''}
        cp "$TMPDIR/native-notebook-tests.log" "$out/"
      '';
    }
  );

  alphal00pDocsPages = mkDocsRuntime (
    alphal00pDocsDerivationArgs
    // {
      pname = "alphal00p-docs-pages";
      buildPhaseCargoCommand = ''
        export ALPHAL00P_DOCS_CHANNEL="''${ALPHAL00P_DOCS_CHANNEL:-latest}"
        export ALPHAL00P_DOCS_SNAPSHOT_TAG="''${ALPHAL00P_DOCS_SNAPSHOT_TAG:-}"
        case "$ALPHAL00P_DOCS_CHANNEL" in
          latest|snapshot) ;;
          *) echo "ALPHAL00P_DOCS_CHANNEL must be latest or snapshot" >&2; exit 2 ;;
        esac
        if [[ "$ALPHAL00P_DOCS_CHANNEL" == latest && -n "$ALPHAL00P_DOCS_SNAPSHOT_TAG" ]] ||
          [[ "$ALPHAL00P_DOCS_CHANNEL" == snapshot && -z "$ALPHAL00P_DOCS_SNAPSHOT_TAG" ]]; then
          echo "ALPHAL00P_DOCS_SNAPSHOT_TAG must be set exactly for snapshot builds" >&2
          exit 2
        fi
        if [[ -z "''${ALPHAL00P_DOCS_GIT_COMMIT:-}" ]]; then
          export ALPHAL00P_DOCS_GIT_COMMIT=${lib.escapeShellArg documentationRevision}
        fi
        if [[ -z "''${ALPHAL00P_DOCS_GIT_TIMESTAMP:-}" ]]; then
          export ALPHAL00P_DOCS_GIT_TIMESTAMP=${lib.escapeShellArg (toString self.lastModified)}
        fi
        ${prepareStaticDocs}
        ${alphal00pDocsValidationCommands}

        docs_args=(
          build
          --product all
          --channel "$ALPHAL00P_DOCS_CHANNEL"
          --output "$out"
          --rustdoc-target-root ${docsRustdocTargetArgument}
        )
        if [[ "$ALPHAL00P_DOCS_CHANNEL" == snapshot ]]; then
          docs_args+=(--snapshot-tag "$ALPHAL00P_DOCS_SNAPSHOT_TAG")
        fi
        ${docsBuilderCommand} "''${docs_args[@]}"
        python3 scripts/check-docs-html.py "$out"

        test -s "$out/index.html"
        test -e "$out/.nojekyll"
        ${alphal00pDocsDeveloperAssertions "$out"}
      '';
    }
  );

in
{
  inherit
    docsSvgAssets
    docsTypstExamples
    docsTypst
    docsFontPath
    linnetPython
    documentationDeveloperScopeSources
    alphal00pDocsCargoArtifacts
    alphal00pDocsNotebooks
    alphal00pDocsCells
    alphal00pDocsCellsTest
    alphal00pDocsNotebookProfile
    alphal00pDocsNativeNotebooks
    notebookPerformancePython
    notebookUfoWheel
    alphal00pDocsPublication
    alphal00pDocsPages
    alphal00pDocsSnapshotFixture
    alphal00pDocsCheck
    watchCheck
    ;
}
