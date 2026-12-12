"""Verify the inventory, article metadata and exact finite outputs."""

from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
TITLE = "Finite field multiplication with one full Frobenius orbit"
URL = "https://github.com/tkmt-lab/one-full-orbit-multiplication"
VERSION = "1.0.0"
FILES = {
    ".github/workflows/check.yml", ".gitignore", ".zenodo.json", "AGENTS.md",
    "Apache-2.0.txt", "CC-BY-4.0.txt", "CHANGELOG.md", "CITATION.cff", "LICENSE",
    "PROVENANCE.json", "README.md", "VERIFICATION-RECORD.md", "changes.md",
    "check_packet.py", "claims.json", "field.py", "paper.pdf", "paper.tex",
    "replay.py", "reproduce.py", "test_reproduce.py",
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read(filename):
    return (ROOT / filename).read_text(encoding="utf-8")


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def inventory():
    seen = set()
    for line in read("MANIFEST.sha256").splitlines():
        h, f = line.split("  ", 1)
        require(f in FILES and f not in seen, "unexpected or repeated path")
        path = ROOT / f
        require(path.is_file() and not path.is_symlink() and path.resolve() == path, f)
        require(digest(path) == h, f"hash mismatch for {f}")
        seen.add(f)
    require(seen == FILES, "missing inventory entry")
    # A standalone packet has its own repository root. In an extracted
    # archive this step is unnecessary and the same inventory still works.
    if (ROOT / ".git").exists():
        proc = subprocess.run(["git", "ls-files", "-z"], cwd=ROOT, check=True,
                              stdout=subprocess.PIPE, timeout=30)
        tracked = set(proc.stdout.decode("utf-8").rstrip("\0").split("\0"))
        require(tracked == FILES | {"MANIFEST.sha256"}, "unexpected tracked paths")


def metadata():
    claims = json.loads(read("claims.json"))
    zen = json.loads(read(".zenodo.json"))
    citation = json.loads(read("CITATION.cff"))
    preferred = citation["preferred-citation"]
    provenance = json.loads(read("PROVENANCE.json"))
    for obj in [claims, zen, citation, preferred, provenance]:
        require(obj["version"] == VERSION, "version")
    for obj in [zen, citation, preferred, provenance]:
        require(obj["title"] == TITLE, "article title")
    require(zen["publication_date"] == citation["date-released"] == preferred["date-released"],
            "date mismatch")
    require(citation["repository-code"] == preferred["url"] ==
            zen["related_identifiers"][0]["identifier"] == URL, "repository link")
    require(zen["publication_type"] == "article" and zen["license"] == "cc-by-4.0",
            "article metadata")
    require("14 for q = 7" in zen["description"] and "13 for q > 7" in zen["description"],
            "cost statement")
    require(claims["main_theorem"] == "degree" and claims["not_claimed"], "claims scope")
    require([x["id"] for x in claims["claims"]] == ["degree", "sextic", "cubic"], "claims")
    readme, tex = read("README.md"), read("paper.tex")
    require(readme.startswith("# " + TITLE) and "Version " + VERSION in readme, "README")
    require(TITLE in tex and URL in tex and "Version " + VERSION in tex, "TeX")
    require(VERSION in read("CHANGELOG.md") and VERSION in read("changes.md"), "changes")
    for name in re.findall(r"\]\(([^)#]+)\)", readme):
        require(name.startswith("https://") or name in FILES, "README link")
    pdf = (ROOT / "paper.pdf").read_bytes()
    require(pdf.startswith(b"%PDF-") and pdf.rstrip().endswith(b"%%EOF"), "PDF")
    hashes = provenance["article_and_claims"]
    require(set(hashes) == {"paper.pdf", "paper.tex", "claims.json"}, "article files")
    for f, h in hashes.items():
        require(h == digest(ROOT / f), "article or claims changed")
    return provenance["witnesses"]


def verify_outputs(expected):
    require(set(expected) == {"degree.json", "sextic.json", "cubic.json"}, "output names")
    with TemporaryDirectory() as directory:
        out = Path(directory) / "results"
        python = [sys.executable, "-B"] + ["-O"] * sys.flags.optimize
        for args in [["reproduce.py", "--output", str(out)], ["replay.py", str(out)]]:
            subprocess.run(python + args, cwd=ROOT, timeout=120, check=True)
        require({f.name: digest(f) for f in out.iterdir()} == expected, "output hashes")


if __name__ == "__main__":
    inventory()
    verify_outputs(metadata())
    print("PASS packet and finite output hashes")
