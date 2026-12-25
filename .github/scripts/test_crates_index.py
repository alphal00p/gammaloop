import io
import json
import unittest
from contextlib import redirect_stderr

import crates_index


def index_file(*records: tuple[str, str], yanked: bool = False) -> str:
    return "".join(
        json.dumps(
            {"name": "spenso", "vers": version, "cksum": checksum, "yanked": yanked}
        )
        + "\n"
        for version, checksum in records
    )


class SparseIndexPathTests(unittest.TestCase):
    def test_follows_cargo_layout_for_every_name_length(self):
        for name, path in [
            ("a", "1/a"),
            ("cc", "2/cc"),
            ("syn", "3/s/syn"),
            ("rand", "ra/nd/rand"),
            ("spenso", "sp/en/spenso"),
            ("feynkit-tropical", "fe/yn/feynkit-tropical"),
        ]:
            with self.subTest(name=name):
                self.assertEqual(crates_index.sparse_index_path(name), path)

    def test_lowercases_names(self):
        self.assertEqual(crates_index.sparse_index_path("Inflector"), "in/fl/inflector")
        self.assertEqual(crates_index.sparse_index_path("ABC"), "3/a/abc")

    def test_rejects_empty_names(self):
        with self.assertRaises(ValueError):
            crates_index.sparse_index_path("")


class HasVersionTests(unittest.TestCase):
    def test_finds_a_listed_version_with_its_checksum(self):
        text = index_file(("0.1.0", "aa"), ("0.2.0", "bb"))
        self.assertTrue(crates_index.has_version(text, "0.2.0", "bb"))
        self.assertFalse(crates_index.has_version(text, "0.3.0", "cc"))
        self.assertFalse(crates_index.has_version("", "0.1.0", "aa"))

    def test_rejects_a_listed_version_with_another_checksum(self):
        with self.assertRaisesRegex(ValueError, "checksum bb, not cc"):
            crates_index.has_version(index_file(("0.2.0", "bb")), "0.2.0", "cc")

    def test_rejects_a_yanked_version(self):
        text = index_file(("0.1.0", "aa")) + index_file(("0.2.0", "bb"), yanked=True)
        self.assertTrue(crates_index.has_version(text, "0.1.0", "aa"))
        with self.assertRaisesRegex(ValueError, "lists 0.2.0 as yanked"):
            crates_index.has_version(text, "0.2.0", "bb")

    def test_reads_records_without_a_yanked_field(self):
        text = json.dumps({"name": "spenso", "vers": "0.2.0", "cksum": "bb"}) + "\n"
        self.assertTrue(crates_index.has_version(text, "0.2.0", "bb"))


class WaitForVersionTests(unittest.TestCase):
    def wait(self, responses, attempts=5):
        urls, delays = [], []

        def fetch(url, user_agent):
            urls.append(url)
            self.assertEqual(user_agent, "agent")
            response = responses.pop(0)
            if isinstance(response, Exception):
                raise response
            return response

        found = crates_index.wait_for_version(
            "spenso",
            "0.2.0",
            "bb",
            user_agent="agent",
            attempts=attempts,
            delay=7,
            fetch=fetch,
            sleep=delays.append,
        )
        return found, urls, delays

    def test_retries_until_the_index_lists_the_version(self):
        stderr = io.StringIO()
        with redirect_stderr(stderr):
            found, urls, delays = self.wait(
                [
                    None,
                    OSError("timed out"),
                    index_file(("0.1.0", "aa")),
                    index_file(("0.2.0", "bb")),
                ]
            )
        self.assertIn("timed out; retrying", stderr.getvalue())
        self.assertTrue(found)
        self.assertEqual(urls, ["https://index.crates.io/sp/en/spenso"] * 4)
        self.assertEqual(delays, [7, 7, 7])

    def test_gives_up_after_the_attempt_bound(self):
        found, urls, delays = self.wait([None] * 3, attempts=3)
        self.assertFalse(found)
        self.assertEqual(len(urls), 3)
        self.assertEqual(delays, [7, 7])


if __name__ == "__main__":
    unittest.main()
