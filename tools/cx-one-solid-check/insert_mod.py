"""Insert the rule probe into the head's numerical module. The author's branch is not changed."""
import sys
from pathlib import Path

path = Path(sys.argv[1])
text = path.read_text()
needle = "mod measure;\n"
insert = (
    "mod measure;\n"
    "#[cfg(test)]\n"
    "mod rule_probe;\n"
    "#[cfg(test)]\n"
    "use native::Index as ProbeIndex;\n"
    "#[cfg(test)]\n"
    "use tolerance::pair_rule_check as probe_pair_rule;\n"
)
if "mod rule_probe;" in text:
    print("already inserted", path)
elif needle not in text:
    raise SystemExit("mod measure not found")
else:
    path.write_text(text.replace(needle, insert, 1))
    print("inserted", path)
