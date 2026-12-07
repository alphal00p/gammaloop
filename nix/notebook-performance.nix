# Marimo and its plotting stack are fixed by the runner. The extension and
# model loader come from the measured revision, including on the first PR
# introducing these gates (whose base need not contain this expression).
{ runner, subject, system ? builtins.currentSystem }:
let
  harness = builtins.getFlake runner;
  measured = (builtins.getFlake subject).packages.${system};
  pkgs = harness.inputs.nixpkgs.legacyPackages.${system};
  docsPkgs = harness.inputs.nixpkgs-docs.legacyPackages.${system};
  python =
    harness.legacyPackages.${system}.notebook-performance-dependencies
      or harness.packages.${system}.notebook-performance-dependencies;
  browsers = docsPkgs.playwright-driver.browsers.override {
    withChromium = false;
    withFirefox = false;
    withWebkit = false;
    withFfmpeg = false;
    withChromiumHeadlessShell = true;
  };
  # The first comparison can use a base predating the fixed package output.
  hostWheel = measured.notebook-host-wheel or measured.development-wheel;
  renderData = measured.gammaloop-render-data or null;
in
pkgs.runCommand "notebook-performance-python" {
  nativeBuildInputs = [ pkgs.makeWrapper ];
  passthru = { inherit hostWheel; };
} ''
  mkdir -p "$out/bin" "$out/site-packages"
  for wheel in ${hostWheel}/dist/*.whl ${measured.notebook-ufo-wheel}/*.whl; do
    ${python}/bin/python -m zipfile -e "$wheel" "$out/site-packages"
  done
  makeWrapper ${python}/bin/python "$out/bin/python" \
    --set PYTHONPATH "$out/site-packages" \
    --set PYTHONNOUSERSITE 1 \
    ${pkgs.lib.optionalString (renderData != null)
      "--set-default SYMBOLICA_DATA_DIRECTORY ${renderData}"} \
    --set MPLBACKEND Agg \
    --set PLAYWRIGHT_BROWSERS_PATH ${browsers} \
    --set FONTCONFIG_FILE ${docsPkgs.makeFontsConf { fontDirectories = [ docsPkgs.roboto docsPkgs.dejavu_fonts ]; }} \
    --prefix PATH : ${pkgs.lib.makeBinPath [ pkgs.stdenv.cc ]}
''
