"""Compare the two builds. OpenCASCADE volumes, validity and face counts decide."""
import collections
import json
import sys
from pathlib import Path


def number(answer):
    if not isinstance(answer, dict) or answer.get("is") == "refused" or "volume" not in answer:
        return None
    if answer.get("volume") is None:
        return None
    return float(answer["volume"]), float(answer.get("within") or 0.0)


def refused(answer):
    if not isinstance(answer, dict):
        return "died"
    if answer.get("is") == "refused":
        return answer.get("code") or "refused"
    return None


def holds(pair, truth):
    if pair is None or truth is None:
        return None
    volume, within = pair
    slack = 1e-7 * max(1.0, abs(truth)) + 1e-9
    return abs(volume - truth) <= within + slack


def apart(left, right):
    if left is None or right is None:
        return False
    slack = 1e-7 * max(1.0, abs(left[0]), abs(right[0])) + 1e-9
    return abs(left[0] - right[0]) > left[1] + right[1] + slack


def saved_volume(answer):
    if not isinstance(answer, dict):
        return None
    saved = answer.get("saved") or []
    if not saved or any(not item.get("read") for item in saved):
        return None
    if any(item.get("valid") is False for item in saved):
        return None
    return sum(item.get("volume") or 0.0 for item in saved), saved


def face_key(answer):
    if not isinstance(answer, dict):
        return None
    saved = answer.get("saved") or []
    if not saved or any(not item.get("read") for item in saved):
        return None
    return tuple(item.get("faces") for item in saved), tuple(bool(item.get("valid")) for item in saved)


def reopen_refused(answer):
    if not isinstance(answer, dict):
        return None
    text = answer.get("reopen")
    if not isinstance(text, str):
        return None
    return text if text.startswith("refused") else None


def main():
    rows = [json.loads(line) for line in Path(sys.argv[1]).read_text().splitlines() if line.strip()]
    out = {
        "main": sys.argv[3],
        "head": sys.argv[4],
        "parts": len(rows),
        "lost_good": [],
        "lost_false": [],
        "wrong": [],
        "changed": [],
        "new_ok": [],
        "reopen": [],
        "iges": [],
        "both_wrong": [],
        "loose": [],
        "died": [],
    }
    counts = collections.Counter()
    for row in rows:
        names = set(row["main"]) | set(row["head"])
        if row.get("main_stopped") or row.get("head_stopped"):
            out["died"].append({
                "id": row["id"], "kind": row["kind"],
                "main": row.get("main_stopped"), "head": row.get("head_stopped"),
            })
        for step in sorted(names):
            main = row["main"].get(step) or {"is": "refused", "code": "missing"}
            head = row["head"].get(step) or {"is": "refused", "code": "missing"}
            left, right = number(main), number(head)
            counts["steps"] += 1
            truth = None
            if step == "open":
                if row["source"].get("valid"):
                    truth = row["source"].get("volume")
            else:
                read = saved_volume(head) or saved_volume(main)
                if read:
                    truth = read[0]
            main_ok = holds(left, truth)
            head_ok = holds(right, truth)
            item = {
                "id": row["id"], "kind": row["kind"], "step": step,
                "main": refused(main) or left, "head": refused(head) or right,
                "truth": truth,
            }
            if left and right and left[1] > 0.02 * max(1.0, abs(left[0])) and step == "open":
                if head and right[1] > 10 * left[1] + 1e-6 * abs(left[0]):
                    out["loose"].append(item)
            if left and not right:
                (out["lost_good"] if main_ok is not False else out["lost_false"]).append(item)
                counts["lost"] += 1
            elif right and not left:
                if head_ok is False:
                    out["wrong"].append(item)
                else:
                    out["new_ok"].append(item)
                counts["new"] += 1
            elif left and right:
                counts["both"] += 1
                if head_ok is False and main_ok is not False:
                    out["wrong"].append(item)
                elif main_ok is False and head_ok is False:
                    out["both_wrong"].append(item)
                elif apart(left, right):
                    out["changed"].append(item)
                faces_m, faces_h = face_key(main), face_key(head)
                if faces_m and faces_h and faces_m != faces_h:
                    item = dict(item)
                    item["faces"] = {"main": faces_m[0], "head": faces_h[0],
                                     "valid": {"main": faces_m[1], "head": faces_h[1]}}
                    out["changed"].append(item)
            else:
                counts["neither"] += 1
                if refused(main) != refused(head):
                    out["changed"].append(item)
            main_re, head_re = reopen_refused(main), reopen_refused(head)
            if head_re and not main_re and left:
                out["reopen"].append({**item, "head_reopen": head_re, "main_reopen": main.get("reopen")})
            for side, answer, other in (("head", head, main), ("main", main, head)):
                iges = answer.get("iges") if isinstance(answer, dict) else None
                other_iges = other.get("iges") if isinstance(other, dict) else None
                if not isinstance(iges, dict):
                    continue
                if iges.get("is") == "written" and isinstance(iges.get("read"), dict):
                    read = iges["read"]
                    pair = number(answer)
                    if read.get("read") and read.get("valid") is False:
                        out["iges"].append({**item, "side": side, "fault": "invalid"})
                    elif read.get("read") and pair and holds(pair, read.get("volume")) is False:
                        out["iges"].append({
                            **item, "side": side, "fault": "volume", "iges_volume": read.get("volume"),
                        })
                if side == "head" and iges.get("is") == "refused":
                    if isinstance(other_iges, dict) and other_iges.get("is") == "written":
                        out["iges"].append({
                            **item, "side": "head", "fault": "new-refusal", "code": iges.get("code"),
                        })
    fix = bool(out["lost_good"] or out["wrong"] or out["changed"] or out["reopen"] or out["iges"])
    out["counts"] = dict(counts)
    out["status"] = "FIX" if fix else "LAND"
    # A changed refusal code, with neither side giving a volume, is a different
    # refusal rather than a lost solid. Keep it visible. It does not by itself
    # fail a part both builds still refuse.
    changed_refusals = [item for item in out["changed"] if isinstance(item["main"], str) and isinstance(item["head"], str)]
    shape_changes = [item for item in out["changed"] if item not in changed_refusals]
    out["changed_refusal"] = changed_refusals
    out["changed"] = shape_changes
    out["status"] = "FIX" if (out["lost_good"] or out["wrong"] or shape_changes or out["reopen"] or out["iges"]) else "LAND"
    Path(sys.argv[2]).write_text(json.dumps(out, indent=1) + "\n")
    print(out["status"], "parts", out["parts"], "counts", out["counts"])
    for key in ("lost_good", "wrong", "changed", "reopen", "iges", "lost_false", "new_ok", "both_wrong", "died"):
        print(key, len(out[key]))
        for item in out[key][:8]:
            print(" ", item["id"], item.get("step"), item.get("kind"))


if __name__ == "__main__":
    main()
