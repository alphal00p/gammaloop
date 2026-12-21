{pkgs}: let
  inherit (pkgs) lib;
  target = pkgs.stdenv.hostPlatform.rust.rustcTarget;
  nixCc = "${pkgs.gcc}/bin/gcc";
in {
  inherit nixCc;
  nixCxx = "${pkgs.gcc}/bin/g++";
  cargoLinkerVar = "CARGO_TARGET_${lib.toUpper (lib.replaceStrings ["-"] ["_"] target)}_LINKER";
  # Keep the Nix compiler wrapper so native search and RUNPATH flags still apply.
  rustFlags =
    "-C linker=${nixCc}"
    + lib.optionalString pkgs.stdenv.hostPlatform.isLinux
    " -C link-arg=-fuse-ld=mold -C link-arg=-B${pkgs.mold}/bin";
}
