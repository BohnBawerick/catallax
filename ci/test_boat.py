"""Boat is a paid runner. Only the heavy Linux jobs may ask for it, and only in a run the owner started on the
owner's own branch. A fork can still write anything into its own copy of a workflow: that is kept out by the
approval GitHub asks for each outside contributor's run, and by Boat's own list of users."""
import pathlib
import re
import unittest

WORKFLOWS = pathlib.Path(__file__).resolve().parent.parent / '.github'
ONLY_THE_OWNER = (
    "${{ vars.USE_BOAT == 'true' && github.repository_owner == github.actor"
    " && github.actor == github.triggering_actor && (github.event_name != 'pull_request'"
    " || github.event.pull_request.head.repo.full_name == github.repository) && 'boat-large' || 'ubuntu-latest' }}")
ROUTED = {'check.yml': {'tests', 'parts'}, 'full.yml': {'tests', 'step', 'target-parts'}}
# Events that run main's workflow for somebody else's change.
FOR_OTHERS = re.compile(r'pull_request_target|workflow_run|issue_comment|discussion|\bissues\b')


def jobs(text):
    """{job: its text} of a workflow."""
    parts = re.split(r'^  ([\w-]+):$', text.split('\njobs:\n', 1)[1], flags=re.M)
    return dict(zip(parts[1::2], parts[2::2]))


class Boat(unittest.TestCase):
    def test_only_the_heavy_jobs_of_the_owner_reach_it(self):
        for path in sorted(p for p in WORKFLOWS.rglob('*') if p.is_file()):
            text = '\n'.join(line for line in path.read_text().splitlines() if not line.lstrip().startswith('#'))
            with self.subTest(path.name):
                routed = ROUTED.get(path.name, set())
                self.assertEqual(len(re.findall('boat', text, re.I)), 2 * len(routed), 'Boat is named elsewhere')
                if '\njobs:\n' not in text:
                    continue
                asked = {job: re.findall(r'^    runs-on: (.*)$', body, re.M) for job, body in jobs(text).items()}
                self.assertEqual({job for job, on in asked.items() if on == [ONLY_THE_OWNER]}, routed)
                for on in (on for job in asked.keys() - routed for on in asked[job]):
                    self.assertRegex(on, r'^((ubuntu|macos|windows)-[\w.-]+|\$\{\{ matrix\.runner \}\})$')
                if FOR_OTHERS.search(text.split('\njobs:\n', 1)[0]):
                    self.assertFalse(routed)
                    self.assertNotRegex(text, r'uses: \./\.github/workflows/')

    def test_a_run_starts_at_most_twelve(self):
        def starts(name):
            text = jobs((WORKFLOWS / 'workflows' / name).read_text())
            shards = (re.search(r'^        shard: \[(.*)\]$', text[job], re.M) for job in ROUTED[name])
            return sum(len(found[1].split(',')) if found else 1 for found in shards)
        merge = starts('check.yml')
        self.assertEqual((merge, merge + starts('full.yml')), (4, 11))


if __name__ == '__main__':
    unittest.main()
