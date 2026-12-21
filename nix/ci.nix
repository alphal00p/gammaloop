{
  workspaceGraph,
  workspacePackages ? workspaceGraph.packages,
  system ? "x86_64-linux",
}: let
  # Symbolica 3.0.0 has no aarch64-linux wheel. Exercise UFO imports on the
  # platforms with a published wheel; the remaining model tests run everywhere.
  ufoWheelTags = {
    x86_64-linux = "manylinux_2_17_x86_64";
    aarch64-darwin = "macosx_11_0_arm64";
  };
  hasUfoWheel = builtins.hasAttr system ufoWheelTags;
  # Compile the integration crate once; groups select disjoint test binaries.
  testFeatures."gammaloop-integration-tests" = ["python-api-tests"];
  testFeatures."gammaloop-api" = if hasUfoWheel then ["ufo-import"] else [];
  # Isolated CFF tests must retain their numerical evaluation oracles.
  testFeatures."three-dimensional-reps" = ["eval"];
  # Nixpkgs Chromium is a Linux runtime; Darwin retains the ordinary native groups.
  groups = builtins.filter (group: group.name != "browser" || system != "aarch64-darwin") [
    {
      name = "feynkit";
      runtimeRenderData = true;
      packages = ["feynkit" "feynkit-amplitude" "feynkit-cff" "feynkit-generator" "feynkit-graph" "feynkit-kinematics" "feynkit-model" "feynkit-observables" "feynkit-py" "feynkit-tensor" "feynkit-ufo"];
    }
    {
      name = "core";
      runtimeRenderData = true;
      runtimeUfoLoader = hasUfoWheel;
      # Shared Python stub generation also enables ufo-import. Preserve the
      # wheel guard for actual imports while retaining loader-version validation.
      # Archive filtersets reject test() predicates, so apply this only when running.
      runFilter =
        if hasUfoWheel then null
        else "not (test(=commands::import::model::tests::ufo_and_json_restrictions_preserve_model_content) or test(=commands::import::model::tests::fresh_sm_ufo_preserves_virtual_gauge_and_covariant_cut_states))";
      packages = [
        "gammaloop-api"
        "gammaloop-tracing-filter"
        "gammaloop-tracing-filter-macros"
        "gammalooprs"
        "three-dimensional-reps"
      ];
    }
    {
      name = "docs";
      runtimeRenderData = true;
      packages = [
        "alphal00p-docs-builder"
        "alphal00p-docs-catalogs"
        "alphal00p-docs-examples"
        "alphal00p-docs-macros"
        "alphal00p-docs-python-exporter"
        "alphal00p-docs-schema"
      ];
    }
    {
      name = "integration";
      runtimeRenderData = true;
      packages = ["gammaloop-integration-tests"];
      filter = "package(gammaloop-integration-tests) & not binary(test_python_api)";
    }
    {
      name = "python-api";
      runtimeRenderData = true;
      packages = ["gammaloop-integration-tests"];
      runtimePythonModule = true;
      filter = "package(gammaloop-integration-tests) & binary(test_python_api)";
      extraFeatures = testFeatures;
    }
    {
      name = "clinnet";
      packages = ["clinnet"];
    }
    {
      name = "linnet";
      runtimeRenderData = true;
      packages = [
        "kurvst"
        "linnet"
        "linnet-py"
        "linnet-render-py"
        "linnest"
      ];
    }
    {
      name = "spenso";
      runtimeRenderData = true;
      packages = [
        "idenso"
        "spenso"
        "spenso-hep-lib"
        "spenso-macros"
        "spynso3"
        "symbolica-notation"
        "symbolica-utils"
        "symbolica-data"
      ];
    }
    {
      name = "browser";
      runtimeRenderData = true;
      runtimeBrowser = true;
      packages = ["linnet-render-py" "spynso3" "feynkit-py"];
      runFilter = "(binary(tensor_paging) or binary(cff_display) or test(=browser_display_fixtures) or test(/view::tests::/) or test(=mathml_view_outlined_exports))";
    }
    {
      name = "vakint";
      runtimeRenderData = true;
      packages = ["vakint"];
    }
  ];
  unique = values:
    builtins.attrNames (builtins.listToAttrs (map (value: {
        name = value;
        value = true;
      })
      values));
  cratePackageDepsAttr = package: "packages.${system}.crate-deps-${package}";
  cratePackageAttr = package: "packages.${system}.crate-${package}";
  crateTestDependencyAttr = representative: "packages.${system}.crate-test-dependencies-${representative}";
  crateTestBinaryAttr = package: "packages.${system}.crate-test-binaries-${package}";
  nextestContextualTestDependencyAttr = target: package: "packages.${system}.crate-test-dependencies-${target}-${package}";
  nextestContextualTestBinaryAttr = target: package: "packages.${system}.crate-test-binaries-${target}-${package}";
  workspaceHackPackage = "gammaloop-workspace-hack";
  # clinnet is binary-only: the flake exposes crate-clinnet, but no
  # crate-deps-clinnet artifact.
  workspacePackagesWithDependencyArtifacts = builtins.filter (package: package != "clinnet") workspacePackages;
  nonWorkspaceHackPackages = builtins.filter (package: package != workspaceHackPackage) workspacePackages;
  workspaceHackCacheAttr = cratePackageDepsAttr workspaceHackPackage;
  gammaloopApiPackageArtifactsAttr = "packages.${system}.gammaloopApiPackageArtifacts";
  workspacePackageGraphAttr = package: cratePackageAttr package;
  mergeDependencySets = sets: let
    attrs = unique (builtins.concatLists (map builtins.attrNames sets));
  in
    builtins.listToAttrs (map (attr: {
        name = attr;
        value = unique (builtins.concatLists (map (set: set.${attr} or []) sets));
      })
      attrs);
  workspaceDependencyNamesFor = package:
    workspaceGraph.resolved_normal_dependencies.${package} or [];
  workspaceTestDependencyNamesFor = package:
    workspaceGraph.test_dependencies.${package} or (workspaceGraph.normal_dependencies.${package} or []);
  workspaceDependencyClosureFor = dependencyNamesFor: package:
    unique (map (entry: entry.key) (builtins.genericClosure {
      startSet = [{key = package;}];
      operator = entry: map (dependency: {key = dependency;}) (dependencyNamesFor entry.key);
    }));
  workspaceTestDependencyClosureFor =
    workspaceDependencyClosureFor workspaceTestDependencyNamesFor;
  workspaceTestComponentMembersFor = package:
    unique (builtins.filter (
        other:
          builtins.elem other (workspaceTestDependencyClosureFor package)
          && builtins.elem package (workspaceTestDependencyClosureFor other)
      )
      workspacePackages);
  workspaceTestComponentRepresentativeFor = package:
    builtins.head (workspaceTestComponentMembersFor package);
  workspaceTestComponentRepresentatives =
    unique (map workspaceTestComponentRepresentativeFor workspacePackages);
  workspaceTestDependencyComponentRepresentatives =
    builtins.filter (representative: representative != workspaceHackPackage) workspaceTestComponentRepresentatives;
  workspaceTestComponentMembers = builtins.listToAttrs (map (representative: {
      name = representative;
      value = workspaceTestComponentMembersFor representative;
    })
    workspaceTestComponentRepresentatives);
  workspaceTestComponentDependencyRepresentativesFor = representative:
    unique (builtins.filter (dependencyRepresentative: dependencyRepresentative != representative) (
      map workspaceTestComponentRepresentativeFor (
        builtins.concatLists (map workspaceTestDependencyNamesFor workspaceTestComponentMembers.${representative})
      )
    ));
  workspaceCratePackageDependencies = builtins.listToAttrs (
    builtins.filter (entry: entry.value != []) (map (package: {
        name = workspacePackageGraphAttr package;
        value = map workspacePackageGraphAttr (workspaceDependencyNamesFor package);
      })
      workspacePackages)
  );
  workspaceCratePackageDependencyEdges = builtins.concatLists (map (dependent:
    map (dependency: {
      inherit dependency dependent;
    })
    (workspaceCratePackageDependencies.${dependent} or []))
  (builtins.attrNames workspaceCratePackageDependencies));
  workspaceCratePackageCacheDependencies = builtins.listToAttrs (map (package: {
      name = workspacePackageGraphAttr package;
      value = [(cratePackageDepsAttr package)];
    })
    workspacePackagesWithDependencyArtifacts);
  workspaceCratePackageCacheArtifactDependencies = builtins.listToAttrs (
    builtins.filter (entry: entry.value != []) (map (package: {
        name = cratePackageDepsAttr package;
        value =
          (
            if package == workspaceHackPackage
            then []
            else ["packages.${system}.cargoArtifacts"]
          )
          ++ map cratePackageDepsAttr (workspaceDependencyNamesFor package)
          ++ (
            if package != workspaceHackPackage && (workspaceDependencyNamesFor package) == [] && builtins.elem package workspaceGraph.symbolica_normal_packages
            then [workspaceHackCacheAttr]
            else []
          );
      })
      workspacePackagesWithDependencyArtifacts)
  );
  workspaceCratePackageCacheArtifactDependencyEdges = builtins.concatLists (map (dependent:
    map (dependency: {
      inherit dependency dependent;
    })
    (workspaceCratePackageCacheArtifactDependencies.${dependent} or []))
  (builtins.attrNames workspaceCratePackageCacheArtifactDependencies));
  workspaceTestDependencyArtifactDependencies = builtins.listToAttrs (map (representative: {
      name = crateTestDependencyAttr representative;
      value =
        [
          "packages.${system}.cargoArtifacts"
          workspaceHackCacheAttr
        ]
        ++ map cratePackageDepsAttr (
          builtins.filter (package: builtins.elem package workspacePackagesWithDependencyArtifacts)
          (unique (builtins.concatLists (map workspaceTestDependencyClosureFor workspaceTestComponentMembers.${representative})))
        )
        ++ map crateTestDependencyAttr (
          builtins.filter (
            dependencyRepresentative: dependencyRepresentative != workspaceHackPackage
          )
          (workspaceTestComponentDependencyRepresentativesFor representative)
        );
    })
    workspaceTestDependencyComponentRepresentatives);
  workspaceTestBinaryArtifactDependencies = builtins.listToAttrs (map (package: {
      name = crateTestBinaryAttr package;
      value = [(crateTestDependencyAttr (workspaceTestComponentRepresentativeFor package))];
    })
    nonWorkspaceHackPackages);
  nextestPackageGroups = builtins.listToAttrs (map (group: {
      name = group.name;
      value = group.packages;
    })
    groups);
  integrationPartitions = [1 2 3 4];
  scheduledNextestNames =
    (builtins.filter (name: name != "integration") (map (group: group.name) groups))
    ++ map (index: "integration-${toString index}") integrationPartitions;
  nextestArchiveAttr = target: "checks.${system}.gammaloop-nextest-binaries-${target}";
  # Runtime closures a group's runner needs besides its archive; integration
  # partitions share the integration group's.
  nextestCheckDependenciesFor = group:
    [(nextestArchiveAttr group.name)]
    ++ (
      if group.runtimePythonModule or false
      then ["packages.${system}.gammaloop-python-module"]
      else []
    )
    ++ (
      if group.runtimeUfoLoader or false
      then ["packages.${system}.gammaloop-ufo-python-runtime"]
      else []
    )
    ++ (
      if group.runtimeRenderData or false
      then ["packages.${system}.gammaloop-render-data"]
      else []
    );
  integrationGroup = builtins.head (builtins.filter (group: group.name == "integration") groups);
  useStaticCargoDyndrv = system == "x86_64-linux";
  dyndrvSharedUnitsAttr = "packages.${system}.dyndrv-ci-shared-units";
  dyndrvNextestGroupNames =
    if useStaticCargoDyndrv
    then map (group: group.name) groups
    else [];
  nextestArchiveDependenciesFor = target:
    if builtins.elem target dyndrvNextestGroupNames
    then [dyndrvSharedUnitsAttr]
    else ["packages.${system}.cargoArtifacts"]
      ++ unique (map crateTestBinaryAttr nextestPackageGroups.${target});
  # The Hakari workspace-hack deps artifact is the root for the
  # Symbolica-containing cache DAG. Higher-level crate cache jobs reach it
  # through their Guppy-resolved workspace cache dependencies.
  nextestBinaryChecks = map nextestArchiveAttr (builtins.attrNames nextestPackageGroups);
  dependencies = mergeDependencySets [
    workspaceCratePackageCacheArtifactDependencies
    workspaceCratePackageCacheDependencies
    workspaceCratePackageDependencies
    workspaceTestDependencyArtifactDependencies
    workspaceTestBinaryArtifactDependencies
    (builtins.listToAttrs (map (group: {
        name = nextestArchiveAttr group.name;
        value = nextestArchiveDependenciesFor group.name;
      })
      groups))
    (builtins.listToAttrs (map (group: {
        name = "packages.${system}.nix-ci-check-gammaloop-nextest-${group.name}";
        value = nextestCheckDependenciesFor group;
      })
      groups))
    (builtins.listToAttrs (map (index: {
        name = "packages.${system}.nix-ci-check-gammaloop-nextest-integration-${toString index}";
        value = nextestCheckDependenciesFor integrationGroup;
      })
      integrationPartitions))
    {
      "packages.${system}.gammaloop" =
        ["checks.${system}.gammaloop-fmt"]
        ++ (if useStaticCargoDyndrv
          then [dyndrvSharedUnitsAttr "packages.${system}.linnest-wasm"]
          else [gammaloopApiPackageArtifactsAttr]);
      "checks.${system}.gammaloop" = ["packages.${system}.gammaloop"];
      "packages.${system}.default" = ["packages.${system}.gammaloop"];
      "packages.${system}.gammaloop-python-module" =
        if useStaticCargoDyndrv
        then [dyndrvSharedUnitsAttr]
        else [ (crateTestDependencyAttr (workspaceTestComponentRepresentativeFor "gammaloop-api")) ];
      "packages.${system}.notebook-host-wheel" =
        if useStaticCargoDyndrv then [dyndrvSharedUnitsAttr] else [];
      ${gammaloopApiPackageArtifactsAttr} = [(cratePackageAttr "gammaloop-api")];
      "packages.${system}.cargoArtifacts" = [workspaceHackCacheAttr];
      "packages.${system}.cargoCheckArtifacts" = ["packages.${system}.cargoArtifacts"];
      ${nextestContextualTestDependencyAttr "python-api" "gammaloop-integration-tests"} =
        workspaceTestDependencyArtifactDependencies.${crateTestDependencyAttr (workspaceTestComponentRepresentativeFor "gammaloop-integration-tests")};
      ${nextestContextualTestBinaryAttr "python-api" "gammaloop-integration-tests"} = [
        (nextestContextualTestDependencyAttr "python-api" "gammaloop-integration-tests")
      ];
      "checks.${system}.gammaloop-check" =
        if useStaticCargoDyndrv then [] else ["packages.${system}.cargoCheckArtifacts"];
      "checks.${system}.gammaloop-clippy" =
        if useStaticCargoDyndrv then [dyndrvSharedUnitsAttr] else ["packages.${system}.cargoCheckArtifacts"];
      "checks.${system}.gammaloop-doc" =
        if useStaticCargoDyndrv then [dyndrvSharedUnitsAttr] else ["packages.${system}.cargoCheckArtifacts"];
      "packages.${system}.alphal00p-docs-pages" =
        if useStaticCargoDyndrv
        then ["packages.${system}.alphal00p-docs-snapshot-fixture"]
        else ["packages.${system}.alphal00p-docs-cargo-artifacts"];
      "packages.${system}.alphal00p-docs-snapshot-fixture" =
        if useStaticCargoDyndrv then [dyndrvSharedUnitsAttr] else ["packages.${system}.alphal00p-docs-cargo-artifacts"];
      "packages.${system}.alphal00p-docs-cargo-artifacts" = [
        (cratePackageDepsAttr "gammaloop-api")
        "packages.${system}.linnest-wasm"
      ];
      "packages.${system}.workspaceBuildArtifacts" = ["packages.${system}.cargoArtifacts"];
      "checks.${system}.gammaloop-nextest-binaries" = nextestBinaryChecks;
      "packages.${system}.linnest-wasm" = ["packages.${system}.linnestWasmCargoArtifacts"];
      "packages.${system}.alphal00p-docs-typst-examples" = ["packages.${system}.linnest-wasm"];
      "checks.${system}.linnest-wasm" = ["packages.${system}.linnest-wasm"];
      "packages.${system}.gammaloop-llvm-coverage" = ["packages.${system}.gammaloop"];
      "packages.${system}.nix-ci-check-alphal00p-docs" = [
        "packages.${system}.alphal00p-docs-typst-examples"
        "packages.${system}.gammaloop-render-data"
        "packages.${system}.notebook-host-wheel"
      ] ++ (if useStaticCargoDyndrv then [
        "packages.${system}.alphal00p-docs-pages"
        "packages.${system}.alphal00p-docs-snapshot-fixture"
      ] else ["packages.${system}.alphal00p-docs-cargo-artifacts"]);
      "packages.${system}.nix-ci-check-gammaloop-doctest" = [
        "packages.${system}.gammaloop-render-data"
      ] ++ (if useStaticCargoDyndrv then [dyndrvSharedUnitsAttr] else ["packages.${system}.cargoCheckArtifacts"]);
      "packages.${system}.nix-ci-check-gammaloop-nextest" =
        nextestBinaryChecks
        ++ [
          "packages.${system}.gammaloop-python-module"
          "packages.${system}.gammaloop-render-data"
        ]
        ++ (if hasUfoWheel then ["packages.${system}.gammaloop-ufo-python-runtime"] else []);
    }
    (if useStaticCargoDyndrv then {
      ${dyndrvSharedUnitsAttr} = ["packages.${system}.linnest-wasm"];
    } else {})
  ];
  missingWorkspaceCratePackageEdges =
    builtins.filter (
      edge: !(builtins.elem edge.dependency (dependencies.${edge.dependent} or []))
    )
    workspaceCratePackageDependencyEdges;
  missingWorkspaceCratePackageCacheArtifactEdges =
    builtins.filter (
      edge: !(builtins.elem edge.dependency (dependencies.${edge.dependent} or []))
    )
    workspaceCratePackageCacheArtifactDependencyEdges;
  reciprocalWorkspaceCratePackageEdges =
    builtins.filter (
      edge: builtins.elem edge.dependent (workspaceCratePackageDependencies.${edge.dependency} or [])
    )
    workspaceCratePackageDependencyEdges;
  formatDependencyEdge = edge: "${edge.dependency} -> ${edge.dependent}";
  selfDependencies =
    builtins.filter (
      attr: builtins.elem attr (dependencies.${attr} or [])
    )
    (builtins.attrNames dependencies);
  validatedDependencies = assert missingWorkspaceCratePackageEdges
  == []
  || builtins.throw "manual NixCI dependency graph is missing workspace crate package dependency edges: ${builtins.concatStringsSep ", " (map formatDependencyEdge missingWorkspaceCratePackageEdges)}";
  assert missingWorkspaceCratePackageCacheArtifactEdges
  == []
  || builtins.throw "manual NixCI dependency graph is missing workspace crate package cache dependency edges: ${builtins.concatStringsSep ", " (map formatDependencyEdge missingWorkspaceCratePackageCacheArtifactEdges)}";
  assert reciprocalWorkspaceCratePackageEdges
  == []
  || builtins.throw "manual NixCI dependency graph contains reciprocal workspace crate package dependency edges: ${builtins.concatStringsSep ", " (map formatDependencyEdge reciprocalWorkspaceCratePackageEdges)}";
  assert selfDependencies
  == []
  || builtins.throw "manual NixCI dependency graph contains self dependencies: ${builtins.concatStringsSep ", " selfDependencies}"; dependencies;
  doNotBuild = unique (
    [
      "checks.${system}.gammaloop"
      "checks.${system}.gammaloop-nextest-binaries"
      "packages.${system}.default"
      "packages.${system}.crane-ci-prebuild"
      "packages.${system}.workspaceBuildArtifacts"
      "packages.${system}.gammaloop-llvm-coverage"
      "packages.${system}.nix-ci-check-gammaloop-nextest"
      "packages.${system}.nix-ci-check-gammaloop-nextest-integration"
    ]
    ++ [
      (crateTestBinaryAttr workspaceHackPackage)
      (workspacePackageGraphAttr workspaceHackPackage)
    ]
    # These producer paths remain in the graph for Crane consumers. Compile
    # them as part of the selected consumers' closures when needed.
    ++ map cratePackageDepsAttr (
      builtins.filter (
        package: package != workspaceHackPackage
      )
      workspacePackagesWithDependencyArtifacts
    )
    ++ map cratePackageAttr nonWorkspaceHackPackages
  );
  primaryChecks =
    [
      "checks.${system}.gammaloop-clippy"
      "checks.${system}.gammaloop-fmt"
      "checks.${system}.gammaloop-guppy-workspace-graph"
      "packages.${system}.nix-ci-check-alphal00p-docs"
      "packages.${system}.nix-ci-check-gammaloop-doctest"
      "packages.${system}.nix-ci-passed"
    ]
    ++ map (name: "packages.${system}.nix-ci-check-gammaloop-nextest-${name}") scheduledNextestNames;
  readinessPackages = [
    "packages.${system}.gammaloop"
    "packages.${system}.notebook-host-wheel"
  ];
  # Schedule the final archive and product jobs. On static cargo-dyndrv
  # hosts they depend on the shared-unit barrier instead of Crane test jobs.
  requiredJobs = unique (map (entry: entry.key) (builtins.genericClosure {
    startSet = map (job: {key = job;}) (primaryChecks ++ readinessPackages);
    operator = entry: map (dependency: {key = dependency;}) (validatedDependencies.${entry.key} or []);
  }));
  onlyBuild = builtins.filter (job: !(builtins.elem job doNotBuild)) requiredJobs;
  # NixCI only schedules jobs it actually builds, so a dependency edge that
  # references an unselected job is rejected as pointing at a non-existent job.
  # The manual graph above is constructed over the full crate/artifact DAG
  # (which keeps the drift and cycle asserts meaningful); here hidden paths are
  # contracted to their nearest built dependency so their ordering is retained.
  selectedJobs = builtins.listToAttrs (map (job: {
      name = job;
      value = true;
    })
    onlyBuild);
  isBuiltJob = job: selectedJobs ? ${job};
  builtDependencyFrontierFor = deps: dependent:
    unique (map (entry: entry.key) (builtins.filter (
        entry: isBuiltJob entry.key
      ) (builtins.genericClosure {
        startSet = map (dependency: {key = dependency;}) (deps.${dependent} or []);
        operator = entry:
          if isBuiltJob entry.key
          then []
          else map (dependency: {key = dependency;}) (deps.${entry.key} or []);
      })));
  buildableDependencies = deps:
    builtins.listToAttrs (
      builtins.filter (entry: entry.value != []) (map (dependent: {
          name = dependent;
          value = builtDependencyFrontierFor deps dependent;
        })
        (builtins.filter isBuiltJob (builtins.attrNames deps)))
    );
  projectedDependencies = buildableDependencies validatedDependencies;
  projectedDependencyClosureFor = dependent:
    map (entry: entry.key) (builtins.genericClosure {
      startSet = map (dependency: {key = dependency;}) (projectedDependencies.${dependent} or []);
      operator = entry:
        map (dependency: {key = dependency;}) (projectedDependencies.${entry.key} or []);
    });
  projectedDependencyCycles = builtins.filter (
    attr: builtins.elem attr (projectedDependencyClosureFor attr)
  ) (builtins.attrNames projectedDependencies);
  validatedProjectedDependencies = assert projectedDependencyCycles
  == []
  || builtins.throw "projected NixCI dependency graph contains cycles through: ${builtins.concatStringsSep ", " projectedDependencyCycles}"; projectedDependencies;
in {
  inherit
    groups
    integrationPartitions
    dyndrvNextestGroupNames
    useStaticCargoDyndrv
    testFeatures
    ufoWheelTags
    workspaceDependencyClosureFor
    workspaceTestComponentRepresentativeFor
    workspaceTestComponentMembers
    workspaceTestComponentDependencyRepresentativesFor
    workspaceTestDependencyComponentRepresentatives
    ;
  publication = {
    local = onlyBuild;
    # The docs runner embeds flake metadata that differs in tracked-path previews.
    sourceRevisionDependent = ["packages.${system}.nix-ci-check-alphal00p-docs"]
      ++ (if useStaticCargoDyndrv then [
        dyndrvSharedUnitsAttr
        "packages.${system}.alphal00p-docs-pages"
        "packages.${system}.alphal00p-docs-snapshot-fixture"
      ] else []);
    producers = builtins.filter (job: !(builtins.elem job primaryChecks)) onlyBuild;
    github = [
      (if useStaticCargoDyndrv then "packages.${system}.notebook-host-wheel" else "packages.${system}.crane-ci-prebuild")
      "packages.${system}.gammaloop"
      "packages.${system}.gammaloop-python-module"
      "legacyPackages.${system}.gammaloop-nextest-binaries"
    ];
    githubMaxNarBytes = 8 * 1024 * 1024 * 1024;
  };
  configuration = {
    systems = [system];
    inherit onlyBuild;
    fail-fast = true;
    fail-on-dangling-dependencies = true;
    # Trial synchronous discovery before jobs start. The earlier concern was
    # evaluating derivation paths for many generated package/check attrs during
    # `show`, including outputs not selected for CI; narrow onlyBuild selection
    # remains important. The manual graph orders compilation barriers before
    # their consumers. It validates the full crate/artifact DAG and contracts
    # hidden paths to the nearest scheduled producers because NixCI requires
    # both endpoints of every edge to be buildable jobs.
    # See https://nix-ci.com/documentation/automatic-dependency-discovery
    # and https://nix-ci.com/documentation/manually-specified-dependencies
    dependency-discovery = {
      enable = true;
      synchronous = true;
    };
    dependencies = validatedProjectedDependencies;
    test = builtins.listToAttrs (map (name: {
      inherit name;
      value = {
        package = "packages.${system}.nix-ci-check-${name}";
        inherit system;
        in-repo = false;
        skip-if-already-passed = true;
        # Keep the legacy repository key available to branches on older Symbolica.
        secrets = ["SYMBOLICA_LICENSE_SIGNED"];
      };
    }) (["alphal00p-docs" "gammaloop-doctest"] ++ map (name: "gammaloop-nextest-${name}") scheduledNextestNames));
    deploy = {
      ci-passed = {
        package = "packages.${system}.nix-ci-passed";
        system = system;
        branches = ":any";
      };
    };
  };
}
