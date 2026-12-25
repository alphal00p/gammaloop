import re
import tomllib
import unittest
from pathlib import Path

import strip_workspace_hack

ROOT = Path(__file__).parents[2]


def publish_crates() -> list[str]:
    workflow = (ROOT / ".github/workflows/release.yml").read_text(encoding="utf-8")
    block = re.search(
        r"^  PUBLISH_CRATES: >-\n((?:    [a-z0-9-]+\n)+)", workflow, re.MULTILINE
    )
    assert block is not None, "release.yml has no PUBLISH_CRATES block"
    return block.group(1).split()


class StripManifestTests(unittest.TestCase):
    def test_removes_optional_target_dependency_and_its_feature_entry(self):
        manifest = """[package]
name = "example"

[dependencies]
serde = "1"
gammaloop-workspace-hack = { version = "0.1", path = "../gammaloop-workspace-hack" }

[target.x86_64-unknown-linux-gnu.dependencies]
gammaloop-workspace-hack = { version = "0.1", path = "../gammaloop-workspace-hack", optional = true }

[features]
native = [
  "dep:gammaloop-workspace-hack",
  "serde/std",
]
codegen = [
  "serde/derive",
  "dep:gammaloop-workspace-hack"
]
"""
        stripped = tomllib.loads(strip_workspace_hack.strip_manifest(manifest))

        self.assertEqual(stripped["dependencies"], {"serde": "1"})
        self.assertEqual(
            stripped["target"]["x86_64-unknown-linux-gnu"]["dependencies"], {}
        )
        self.assertEqual(
            stripped["features"], {"native": ["serde/std"], "codegen": ["serde/derive"]}
        )

    def test_refuses_references_it_cannot_remove(self):
        manifest = """[package]
name = "example"

[features]
native = ["dep:gammaloop-workspace-hack", "serde/std"]
"""
        with self.assertRaisesRegex(ValueError, "cannot remove"):
            strip_workspace_hack.strip_manifest(manifest)

    def test_every_public_manifest_strips_cleanly(self):
        crates = set(publish_crates())
        for path in sorted(ROOT.glob("crates/*/Cargo.toml")):
            text = path.read_text(encoding="utf-8")
            if tomllib.loads(text)["package"]["name"] in crates:
                with self.subTest(manifest=path.parent.name):
                    strip_workspace_hack.strip_manifest(text)


if __name__ == "__main__":
    unittest.main()
