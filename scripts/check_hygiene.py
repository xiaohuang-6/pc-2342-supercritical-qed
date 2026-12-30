"""Hygiene, leak, bytecode, and ISSUE.md structural validator for PC-2342."""
import os
import re
import sys

LEAK_PATTERNS = [
    r"/pscratch/",
    r"/global/homes/",
    r"/Users/",
    r"answer_keys",
    r"queue_200\.json",
    r"_ref_11303\.json",
]

EXPECTED_HEADERS = [
    "### Problem",
    "### Which open part does this address?",
    "### Earlier submissions this builds on",
    "### Result",
    "### Claim",
    "### Checker verdict",
    "### Materials",
    "### AI trajectory",
    "### Sources used",
    "### Tools used",
    "### AI models and settings",
    "### Harness",
    "### Approximate AI working time",
    "### Tokens or cost",
    "### Contributors",
    "### Notes",
    "### Confirmation",
    "### Credit consent",
]


def main():
    pyc_count = 0
    bad_files = []
    leak_hits = 0
    for dp, dns, fns in os.walk("."):
        dns[:] = [d for d in dns if d != ".git"]
        for fn in fns:
            full = os.path.join(dp, fn)
            rel = os.path.relpath(full, ".")
            if fn.endswith(".pyc") or "__pycache__" in dp:
                pyc_count += 1
            if fn.lower().endswith((".pdf", ".tex", ".sty", ".cls")):
                bad_files.append(rel)
            if rel in ("scripts/check_hygiene.py",) or fn == "crosscheck":
                continue
            try:
                with open(full, "r", encoding="utf-8") as f:
                    txt = f.read()
            except Exception:
                continue
            for pat in LEAK_PATTERNS:
                if re.search(pat, txt):
                    print(f"LEAK HIT ({pat}) in {rel}", file=sys.stderr)
                    leak_hits += 1

    print(f"PYC_COUNT={pyc_count} LEAK_HITS={leak_hits} BAD_FILES={len(bad_files)}")
    if pyc_count != 0 or leak_hits != 0 or bad_files:
        if bad_files:
            print("Forbidden files:", bad_files, file=sys.stderr)
        sys.exit(1)

    # Validate ISSUE.md if present
    if os.path.exists("ISSUE.md"):
        with open("ISSUE.md", "r", encoding="utf-8") as f:
            body = f.read()
        lines = body.splitlines()
        headers = [l for l in lines if l.startswith("### ")]
        nested = [l for l in lines if l.startswith("#### ") or re.match(r"^>\s*###", l)]
        bad_math_quote = [l for l in lines if re.match(r"^>\s*```math", l)]
        assert headers == EXPECTED_HEADERS, f"Header mismatch ({len(headers)}): {headers}"
        assert not nested, f"Nested headers found: {nested}"
        assert not bad_math_quote, f"Forbidden '> ```math' found: {bad_math_quote}"
        # Balanced $$ and $ outside code spans / code blocks
        stripped = re.sub(r"```.*?```", "", body, flags=re.S)
        stripped = re.sub(r"`[^`]*`", "", stripped)
        n_dd = stripped.count("$$")
        assert n_dd % 2 == 0, f"Unbalanced $$: {n_dd}"
        no_dd = stripped.replace("$$", "")
        no_esc = no_dd.replace(r"\$", "")
        n_d = no_esc.count("$")
        assert n_d % 2 == 0, f"Unbalanced $: {n_d}"
        # Check zero placeholder SHAs or TODOs
        assert "PLACEHOLDER" not in body and "TODO" not in body
        print(f"ISSUE.md OK: {len(headers)} headers, $$={n_dd}, $={n_d}, zero nested/quoted-math")
    print("Hygiene check PASS")


if __name__ == "__main__":
    main()
