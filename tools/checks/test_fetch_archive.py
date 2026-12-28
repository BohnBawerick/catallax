"""A cut-short archive is fetched again, and never more than a few times."""
import contextlib
import hashlib
import io
from pathlib import Path
import tempfile
import unittest

import fetch_archive

WHOLE = b'every test program'


class FetchArchiveTests(unittest.TestCase):
    def run_with(self, deliveries):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / 'tests.tar.zst'
            path.write_bytes(deliveries[0])
            later, fetched = iter(deliveries[1:]), []

            def fetch():
                fetched.append(True)
                path.write_bytes(next(later))

            with contextlib.redirect_stdout(io.StringIO()):
                good = fetch_archive.verify(path, hashlib.sha256(WHOLE).hexdigest(), fetch)
            return good, len(fetched)

    def test_a_whole_file_is_not_fetched_again(self):
        self.assertEqual(self.run_with([WHOLE]), (True, 0))

    def test_a_cut_file_is_fetched_again_until_whole(self):
        self.assertEqual(self.run_with([WHOLE[:5], WHOLE[:9], WHOLE]), (True, 2))

    def test_it_gives_up_after_three_more_fetches(self):
        self.assertEqual(self.run_with([b''] * 4), (False, 3))


if __name__ == '__main__':
    unittest.main()
