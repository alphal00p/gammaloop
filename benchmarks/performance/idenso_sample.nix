# Compile the same measurement-only source against each revision's normal
# `idenso` build. The revision owns all production code, dependencies, features
# and flags.
{
  revisionRoot,
  revision,
  system ? builtins.currentSystem,
}: let
  # CI checks each revision out as a shallow clone.
  measured = builtins.getFlake "git+file://${toString revisionRoot}?rev=${revision}&shallow=1";
  pkgs = measured.inputs.nixpkgs.legacyPackages.${system};
  craneLib = measured.inputs.crane.mkLib pkgs;
  crate =
    measured.legacyPackages.${system}.crate-idenso or measured.packages.${system}.crate-idenso;
  # `cargoWithProfile` builds the crate's own profile. Cargo names the output
  # directory after it, except for the built-in profiles with a shared one.
  sharedDirectories = {
    dev = "debug";
    test = "debug";
    bench = "release";
  };
  examples = "target/${sharedDirectories.${crate.CARGO_PROFILE} or crate.CARGO_PROFILE}/examples";
  compiled = crate.overrideAttrs (old: let
    buildCommands = builtins.filter (pkgs.lib.hasPrefix "cargoWithProfile build ") (pkgs.lib.splitString "\n" old.buildPhase);
    testCommand =
      builtins.replaceStrings
      ["cargoWithProfile build "]
      ["cargoWithProfile test --example idenso_sample "]
      (builtins.head buildCommands);
  in
    # Crane has already rendered cargoExtraArgs into buildPhase. Preserve its
    # package/features/profile selection and add only the shared example target.
    assert builtins.length buildCommands == 1;
    assert pkgs.lib.hasInfix " -p idenso " (builtins.head buildCommands); {
      pname = "gammaloop-idenso-performance-sample";
      PERFORMANCE_REVISION = revision;
      doCheck = true;
      postPatch =
        (old.postPatch or "")
        + ''
          mkdir -p crates/idenso/examples
          cp ${./idenso_sample.rs} crates/idenso/examples/idenso_sample.rs
        '';
      buildPhase =
        builtins.replaceStrings
        ["cargoWithProfile build "]
        ["cargoWithProfile build --example idenso_sample "]
        old.buildPhase;
      checkPhase = ''
        runHook preCheck
        # Licenses never enter a derivation. Run the license-free tests here and
        # keep the test binary, which is not the uplifted example itself, for the
        # invoking user.
        ${testCommand} -- --skip licensed_
        mapfile -t testBinaries < <(find ${examples} -maxdepth 1 -type f -executable \
          -name 'idenso_sample-*' ! -samefile ${examples}/idenso_sample)
        if [ "''${#testBinaries[@]}" -ne 1 ]; then
          echo "expected one idenso_sample test binary, found ''${#testBinaries[@]}: ''${testBinaries[*]}" >&2
          exit 1
        fi
        cp "''${testBinaries[0]}" ${examples}/idenso_sample_tests
        runHook postCheck
      '';
    });
in
  assert builtins.match "[0-9a-f]{40}" revision != null;
    pkgs.runCommand "gammaloop-idenso-performance-sample-${revision}" {
      nativeBuildInputs = [pkgs.gnutar pkgs.zstd craneLib.inheritCargoArtifactsHook];
      buildInputs = [pkgs.stdenv.cc.cc.lib pkgs.gcc.cc.lib];
    } ''
      inheritCargoArtifacts ${compiled} target
      for binary in idenso_sample idenso_sample_tests; do
        install -D -m0755 "${examples}/$binary" "$out/bin/$binary"
      done
    ''
