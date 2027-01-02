"""A step of the engine ends when its deadline passes, when its user cancels it and when it has
gone more steps than a request may. A loop sees that only if it asks: with a tick
(crates/catallax-numbers/src/stop.rs) or with a charge. So every `loop` and `while` of the crates
below asks, and every `for` that stands in two other loops. One that needs none has a comment
right above it that says why: "No tick: a list written in the source."

A helper thread has the limits of its request only if it is given them. A file whose threads each
run a request of their own says so: "No limits: the request begins on this thread." """

import pathlib
import re
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2] / "crates"
PLACES = ("catallax-import/src/tolerant", "catallax-features/src", "catallax-trace/src")
LOOP = re.compile(r"^( *)(?:'\w+: )?(?:let .*= |return |.*= )?(loop \{|while .*|for .* in .*)$")
ASKS = re.compile(
    r"\btick\(\)|\bcheck_deadline|\bcharge\w*\(|\bcheck_work|\bdebit_work|\bcheckpoint\("
)
REASON = re.compile(r"^ *// .*\bNo tick: \w")
# So many rounds as the source says.
SHORT = re.compile(
    r" in (?:\(?\d+\.\.=?\d+\)?|\(?0\.\.=?(?:[\w]+::)?[A-Z][A-Z_0-9]*\)?|\[[^\[\]]*\])"
    r"(?:\.(?:into_iter|iter|enumerate|rev)\(\))* \{$"
)
TESTS = re.compile(r"^#\[cfg\(test\)\]\n(?:#\[.*\]\n)*(?:pub )?mod \w+ \{", re.M)
THREADS = re.compile(r"\bthread::(?:scope|spawn|Builder)\b")
LIMITED = re.compile(r"\b(?:Helpers|Limits|limits|helpers)\b|\bNo limits: \w")


def code(text):
    """A file without the tests at its end."""
    tests = TESTS.search(text)
    return text[: tests.start()] if tests else text


def deaf(text):
    """The lines of the loops that never ask whether they have to end."""
    lines = code(text).split("\n")
    found, open_loops = [], []
    for at, line in enumerate(lines):
        indent = len(line) - len(line.lstrip())
        if line.strip():
            open_loops = [own for own in open_loops if indent > own or line.startswith(" " * own + "{")]
        loop = LOOP.match(line)
        if not loop or line.lstrip().startswith("//"):
            continue
        own = len(loop.group(1))
        outside = len(open_loops)
        open_loops.append(own)
        header = line
        end = at + 1
        while end < len(lines) and not header.endswith("{") and lines[end] != " " * own + "{":
            header += " " + lines[end].strip()
            end += 1
        while end < len(lines) and not lines[end].startswith(" " * own + "}"):
            end += 1
            # A closure in the header: the body comes after it.
            if end < len(lines) and re.match(" " * own + r"\}.*\{$", lines[end]):
                end += 1
        if loop.group(2).startswith("for ") and (outside < 2 or SHORT.search(header)):
            continue
        body = "\n".join(own for own in lines[at : end + 1] if not own.lstrip().startswith("//"))
        above = at - 1
        while above >= 0 and lines[above].lstrip().startswith("//") and not REASON.match(lines[above]):
            above -= 1
        if not ASKS.search(body) and not REASON.match(lines[above]):
            found.append(at + 1)
    return found


class LoopsCanStop(unittest.TestCase):
    def test_every_loop_asks_whether_it_has_to_end(self):
        found = []
        for place in PLACES:
            for path in sorted((ROOT / place).rglob("*.rs")):
                if "tests" not in path.stem:
                    name = path.relative_to(ROOT).as_posix()
                    found += [f"{name}:{line}" for line in deaf(path.read_text())]
        self.assertEqual(
            found, [], "call catallax_numbers::tick() first in the loop, or say above it: No tick: why"
        )

    def test_every_helper_thread_has_the_limits_of_its_request(self):
        found = []
        for path in sorted(ROOT.glob("*/src/**/*.rs")):
            text = code(path.read_text())
            if path.name not in ("tests.rs", "table.rs") and "tests" not in path.stem and THREADS.search(text) and not LIMITED.search(text):
                found.append(path.relative_to(ROOT).as_posix())
        self.assertEqual(found, [], "run the thread's part under catallax_numbers::Limits")

    def test_it_sees_a_loop_that_cannot_stop(self):
        for planted in (
            "    loop {\n        x += 1;\n    }",
            "    while a < b {\n        // tick()\n        a = next(a);\n    }",
            "    while let Some(x) = list\n        .pop()\n    {\n        out.push(x);\n    }",
            "    for a in &x {\n        for b in &y {\n            for c in &z {\n                f(a, b, c);\n"
            "            }\n        }\n    }",
        ):
            self.assertTrue(deaf(planted), planted)
        for fine in (
            "    loop {\n        catallax_numbers::tick();\n        x += 1;\n    }",
            "    while open {\n        dec.charge_work(1)?;\n    }",
            "    // No tick: three corners.\n    while i < 3 {\n        i += 1;\n    }",
            "    for a in &x {\n        for b in &y {\n            for c in 0..3 {\n                f(a, b, c);\n"
            "            }\n        }\n    }",
        ):
            self.assertEqual(deaf(fine), [], fine)


if __name__ == "__main__":
    unittest.main()
