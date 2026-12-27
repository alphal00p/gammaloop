# Compile the same measurement-only source against each revision's normal
# `spenso` build, which enables its `symbolica` feature. The revision owns all
# production code, dependencies, features and flags.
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
    measured.legacyPackages.${system}.crate-spenso or measured.packages.${system}.crate-spenso;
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
      ["cargoWithProfile test --example spenso_sample "]
      (builtins.head buildCommands);
  in
    # Crane has already rendered cargoExtraArgs into buildPhase. Preserve its
    # package/features/profile selection and add only the shared example target.
    assert builtins.length buildCommands == 1;
    assert pkgs.lib.hasInfix " -p spenso " (builtins.head buildCommands); {
      pname = "gammaloop-spenso-performance-sample";
      PERFORMANCE_REVISION = revision;
      doCheck = true;
      postPatch =
        (old.postPatch or "")
        + ''
          mkdir -p crates/spenso/examples
          cp ${./spenso_sample.rs} crates/spenso/examples/spenso_sample.rs
        '';
      buildPhase =
        builtins.replaceStrings
        ["cargoWithProfile build "]
        ["cargoWithProfile build --example spenso_sample "]
        old.buildPhase;
      checkPhase = ''
        runHook preCheck
        # Licenses never enter a derivation. Run the license-free tests here and
        # keep the test binary, which is not the uplifted example itself, for the
        # invoking user.
        ${testCommand} -- --skip licensed_
        mapfile -t testBinaries < <(find ${examples} -maxdepth 1 -type f -executable \
          -name 'spenso_sample-*' ! -samefile ${examples}/spenso_sample)
        if [ "''${#testBinaries[@]}" -ne 1 ]; then
          echo "expected one spenso_sample test binary, found ''${#testBinaries[@]}: ''${testBinaries[*]}" >&2
          exit 1
        fi
        cp "''${testBinaries[0]}" ${examples}/spenso_sample_tests
        runHook postCheck
      '';
    });
in
  assert builtins.match "[0-9a-f]{40}" revision != null;
    pkgs.runCommand "gammaloop-spenso-performance-sample-${revision}" {
      nativeBuildInputs = [pkgs.gnutar pkgs.zstd craneLib.inheritCargoArtifactsHook];
      buildInputs = [pkgs.stdenv.cc.cc.lib pkgs.gcc.cc.lib];
    } ''
      inheritCargoArtifacts ${compiled} target
      for binary in spenso_sample spenso_sample_tests; do
        install -D -m0755 "${examples}/$binary" "$out/bin/$binary"
      done
    ''
