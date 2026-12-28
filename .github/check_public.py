"""Quality check for this repository. Standard library only.  python .github/check_public.py [--fix]
Checks the galleries, FIGURES.csv, links, alt texts, repeated pictures and stray files.
--fix refreshes hashes, sizes and counts; everything else has to be mended by hand."""
import collections, csv, hashlib, os, re, subprocess, sys, urllib.parse
os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
PIC = (".png", ".svg", ".jpg", ".jpeg", ".gif", ".webp"); bad = []; note = []
if os.path.isdir(".git"):
    T = subprocess.run(["git", "ls-files", "-z", "--cached", "--others", "--exclude-standard"], capture_output=True, text=True).stdout.split("\0")
else:                                                      # a downloaded archive
    T = [os.path.relpath(os.path.join(d, f), ".").replace(os.sep, "/") for d, _, l in os.walk(".") for f in l if "__pycache__" not in d]
T = sorted(f for f in T if f and os.path.exists(f))
sha = lambda f: hashlib.sha256(open(f, "rb").read()).hexdigest()
read = lambda f: open(f, encoding="utf-8", errors="ignore").read()

INDEX = "figures/FIGURES.csv"; HEAD = ["collection", "item", "made_with", "path", "bytes", "sha256"]
R = list(csv.DictReader(open(INDEX, newline=""))); listed = {r["path"] for r in R}
F = [f for f in T if f.startswith("figures/") and not f.endswith((".md", ".csv"))]
twin = lambda f: f.endswith(".svg") and os.path.exists(f[:-4] + ".png")          # vector copy of a plot that is shown as PNG
n = collections.Counter(r["collection"] for r in R if r["path"].lower().endswith(PIC) and os.path.exists(r["path"]) and not twin(r["path"]))
page = read("figures/README.md"); counts = re.findall(r"\]\(([\w-]+)/README\.md\) \| (\d+) \|", page)
if "--fix" in sys.argv:
    R = [r for r in R if os.path.exists(r["path"])]
    for r in R: r["bytes"], r["sha256"] = os.path.getsize(r["path"]), sha(r["path"])
    w = csv.DictWriter(open(INDEX, "w", newline=""), HEAD, lineterminator="\n"); w.writeheader(); w.writerows(R)
    open("figures/README.md", "w", encoding="utf-8").write(re.sub(r"(\]\(([\w-]+)/README\.md\) \| )\d+( \|)", lambda m: m[1] + str(n[m[2]]) + m[3], page))
else:
    for r in R:
        if not os.path.exists(r["path"]): bad.append("listed but missing: " + r["path"])
        elif sha(r["path"]) != r["sha256"]: bad.append("hash differs from FIGURES.csv: " + r["path"])
    bad += ["count for %s is %s, should be %d" % (c, k, n[c]) for c, k in counts if int(k) != n[c]]
bad += ["not in FIGURES.csv: " + f for f in F if f not in listed]
h = collections.defaultdict(list)
for f in F: h[sha(f)].append(f)
bad += ["same picture twice: " + ", ".join(v) for v in h.values() if len(v) > 1]
bad += ["%s is a second copy of %s; link to the gallery" % (f, h[sha(f)][0]) for f in T if f.startswith("framework/") and f.lower().endswith(PIC) and sha(f) in h]
for d in sorted({f.split("/")[1] for f in F}):
    g = "".join(read(f) for f in T if f.startswith("figures/%s/" % d) and f.endswith(".md"))
    bad += ["not shown in its gallery: " + f for f in F if f.startswith("figures/%s/" % d) and f.lower().endswith(PIC) and not twin(f) and urllib.parse.quote(f[len("figures/%s/" % d):]) not in g and f[len("figures/%s/" % d):] not in g and 'src="%s"' % f.split("/")[-1] not in g]

# Texts whose checksum is recorded elsewhere are kept as issued, so their old links are only counted.
sums = "".join(read(f) for f in T if f.endswith((".json", ".csv", ".txt", ".sha256")))
for f in T:
    if not f.endswith(".md"): continue
    t = re.sub(r"```.*?```|`[^`\n]*`|\$\$.*?\$\$|\$[^$\n]*\$", "", read(f), flags=re.S); fixed = sha(f) in sums
    for m in re.finditer(r"\]\(([^)\s]+)(?:\s+\"[^\"]*\")?\)|(?:src|href)=\"([^\"]+)\"", t):
        u = (m[1] or m[2]).strip("<>")
        if re.match(r"(https?:|mailto:|#)", u) or not re.search(r"[./]", u): continue
        if not os.path.exists(os.path.normpath(os.path.join(os.path.dirname(f), urllib.parse.unquote(u.split("#")[0])))): (note if fixed else bad).append("broken link in %s: %s" % (f, u))
    bad += ["picture without alt text in " + f for m in re.finditer(r"<img(?![^>]*alt=\"[^\"]+\")[^>]*>", t)]
own = ["README.md", "KNOWN_ISSUES.md"] + [f for f in T if re.match(r"(figures|tables|animations)/.*\.md$", f)]
bad += ["'%s' in %s" % (m[0], f) for f in own if os.path.exists(f) for m in re.finditer(r"dark energy|candidate law|\bTODO\b|/Users/\w+|/home/\w+", read(f), re.I)]
bad += ["stray file: " + f for f in T if re.search(r"(^|/)(\.DS_Store|\._|Thumbs\.db)|~$|_private\.", f)]
bad += ["larger than 95 MB (GitHub stops at 100): " + f for f in T if os.path.getsize(f) > 95e6]
for b in bad: print("PROBLEM ", b)
print("%d files, %d gallery files, %d problems. %d old links in checksummed texts, left as issued." % (len(T), len(F), len(bad), len(note)))
sys.exit(1 if bad else 0)
