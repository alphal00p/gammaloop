{
  pkgs,
  driver,
  toolchain,
  craneLib,
  cargoLocks,
  fallbackCargoVendorDir,
  cargoVendorDir,
  graph,
  sourceFor,
  nativeBuildInputs,
  buildInputs,
  environment,
  rustFlags,
}: let
  inherit (pkgs) lib;
  readLock = path: (builtins.fromTOML (builtins.readFile path)).package;
  mainPackages = readLock (builtins.head cargoLocks);
  lockPackages = lib.concatMap readLock cargoLocks;
  sourceKey = package: "${package.name}@${package.version}:${package.source}";
  registryPackages =
    lib.listToAttrs (map (package: lib.nameValuePair (sourceKey package) package)
      (lib.filter (p: p ? checksum) lockPackages));

  sourceForUnit = unit: package:
    if package.directory != null
    then sourceFor unit package
    else if lib.hasPrefix "registry+" package.source
    then craneLib.downloadCargoPackage registryPackages.${sourceKey package}
    else let
      repository = lib.head (lib.splitString "#" (lib.removePrefix "git+" package.source));
      directory = builtins.hashString "sha256" repository;
      vendor =
        if lib.any (locked: locked ? source && sourceKey locked == sourceKey package) mainPackages
        then cargoVendorDir
        else fallbackCargoVendorDir;
    in "${vendor}/${directory}/${package.name}-${package.version}";

  rustc = "${toolchain}/bin/rustc";
  targetEnvironments = lib.genAttrs ["" graph.host] (target:
    pkgs.runCommand "dyndrv-cargo-target-environment" {} ''
      ${driver.TARGET_ENV} ${rustc} ${lib.escapeShellArg target} "$out"
    '');

  identity = key: builtins.substring 0 16 key;
  artifactName = key: artifact: let
    parts = lib.splitString "." artifact.fileName;
  in
    if artifact.kind == "executable"
    then "${artifact.fileName}-${identity key}"
    else "${lib.concatStringsSep "." (lib.init parts)}-${identity key}.${lib.last parts}";

  units = lib.mapAttrs (key: unit: let
    package = graph.packages.${unit.package};
    isScript = unit.mode == "run-custom-build";
    source = sourceForUnit unit package;
    direct = map (edge: {key = builtins.elemAt edge 1;}) unit.dependencies;
    linkClosure = builtins.genericClosure {
      startSet = direct;
      operator = {key}: let
        dependency = graph.units.${key};
      in
        if dependency.mode == "run-custom-build" || dependency.kind == ["bin"]
        then []
        else map (edge: {key = builtins.elemAt edge 1;}) dependency.dependencies;
    };
    describe = id: let
      dependency = graph.units.${id};
      output = units.${id};
    in {
      inherit (dependency) mode kind target;
      inherit (graph.packages.${dependency.package}) links;
      output = toString output;
      flags =
        if dependency.mode == "run-custom-build"
        then toString output.flags
        else null;
      artifacts =
        map (artifact: {
          inherit (artifact) kind;
          path = "${output}/${artifactName id artifact}";
        }) (
          if dependency.plan == null
          then []
          else dependency.plan.artifacts
        );
    };
    recipe = {
      inherit package unit rustc source;
      identity = identity key;
      # Insta resolves file!() relative to the runner's relocated workspace.
      rustflags =
        lib.splitString " " rustFlags
        ++ [
          (if package.directory != null
           then "--remap-path-prefix=${source}/="
           else "--remap-path-prefix=${source}=/cargo/${package.name}-${package.version}")
        ];
      cargo = "${toolchain}/bin/cargo";
      rustdoc = "${toolchain}/bin/rustdoc";
      targetEnv =
        if isScript
        then
          toString
          targetEnvironments.${
            if unit.platform == null
            then ""
            else unit.platform
          }
        else null;
      compileWrap = driver.COMPILE_WRAP;
      buildWrap = driver.BUILD_WRAP;
      envWrap = driver.ENV_WRAP;
      dependencies = map (edge:
        describe (builtins.elemAt edge 1)
        // {
          alias = builtins.head edge;
        })
      unit.dependencies;
      linkClosure =
        if isScript
        then []
        else map ({key}: describe key) linkClosure;
    };
  in
    pkgs.runCommand "dyndrv-${package.name}-${package.version}-${unit.mode}-${identity key}" (environment
      // {
        outputs =
          if isScript
          then ["out" "flags"]
          else ["out"];
        nativeBuildInputs = nativeBuildInputs ++ [pkgs.python313];
        inherit buildInputs;
        NIX_NO_SELF_RPATH = 1;
        unitRecipe = builtins.toJSON recipe;
        passAsFile = ["unitRecipe"];
        passthru = {
          artifacts =
            map (artifact: {
              inherit (artifact) kind;
              name = artifactName key artifact;
            }) (
              if unit.plan == null
              then []
              else unit.plan.artifacts
            );
          inherit (unit) target kind mode features;
          packageName = package.name;
        };
      }) ''
      python3 ${../scripts/build_dyndrv_ci_unit.py}
    '')
  graph.units;
in
  assert graph.version == 1; {
    inherit units;
    roots = lib.mapAttrs (_: map (key: units.${key})) graph.roots;
  }
