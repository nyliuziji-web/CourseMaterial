import glob
import os
import re
import shutil
import subprocess
import sys
import time
import uuid
from pathlib import Path

ROOT_DIR = Path(__file__).resolve().parent.parent
BUILD_DIR = ROOT_DIR / "build"
EXAMPLE_DIR = ROOT_DIR / "example"

sys.path.insert(0, str(ROOT_DIR))
from compile import publish_files, tex_escape_name, paper_title_prefix

XELATEX = None


def natural_key(s):
    return re.sub(r'(\d+)', lambda m: m.group(1).zfill(10), s)


def find_xelatex():
    tex = os.environ.get("XELATEX")
    if tex:
        return tex
    tex = shutil.which("xelatex")
    if tex:
        return tex
    patterns = []
    if sys.platform == "win32":
        for root in ("D:\\texlive", "C:\\texlive", "C:\\Program Files\\MiKTeX"):
            patterns.append(root + "\\**\\xelatex.exe")
    elif sys.platform == "darwin":
        patterns.extend([
            "/Library/TeX/texbin/xelatex",
            "/usr/local/texlive/*/bin/*/xelatex",
            "/opt/homebrew/bin/xelatex",
        ])
    else:
        patterns.extend([
            "/usr/bin/xelatex",
            "/usr/local/bin/xelatex",
            "/usr/texbin/xelatex",
        ])
    for p in patterns:
        for m in sorted(glob.glob(p, recursive=True)):
            return m
    print("Error: xelatex not found.", file=sys.stderr)
    sys.exit(1)


def get_tex_files(directory):
    """Return list of (teacher, stem), grouped by teacher then natural stem order."""
    result = []
    for f in sorted(directory.glob("*.tex"), key=lambda x: natural_key(x.stem)):
        if f.stem.startswith("_") or f.stem.startswith("."):
            continue
        result.append(("", f.stem))
    for sub in sorted(directory.iterdir(), key=lambda x: natural_key(x.name)):
        if not sub.is_dir():
            continue
        for f in sorted(sub.glob("*.tex"), key=lambda x: natural_key(x.stem)):
            if f.stem.startswith("_") or f.stem.startswith("."):
                continue
            result.append((sub.name, f.stem))
    return result


def git_changed_files():
    """Changed file paths (vs HEAD, incl. untracked) or None if git unavailable."""
    if shutil.which("git") is None:
        return None
    files = set()
    for cmd in (
        ["git", "diff", "--name-only", "--no-renames", "-z", "HEAD"],
        ["git", "ls-files", "--others", "--exclude-standard", "-z"],
    ):
        try:
            out = subprocess.run(cmd, cwd=ROOT_DIR, capture_output=True, check=True)
        except (OSError, subprocess.SubprocessError):
            return None
        paths = out.stdout.decode("utf-8", errors="surrogateescape").split("\0")
        files.update(path for path in paths if path)
    return files


def affected_courses(files):
    """Set of (src_type, course) changed, or None for full rebuild."""
    if files is None or "preamble.tex" in files:
        return None
    affected = set()
    for f in files:
        parts = Path(f).parts
        if len(parts) >= 2 and parts[0] in ("exam", "homework"):
            affected.add((parts[0], parts[1]))
    return affected


def generate_tex(src_type, course_name, files, show_solutions):
    lines = [
        "% Auto-generated",
        "\\documentclass[10pt,a4paper]{ctexart}",
        "\\input{preamble.tex}",
    ]
    if show_solutions:
        lines.append("\\ShowSolutionstrue")
    lines.append("\\begin{document}")
    lines.append("\\tableofcontents")
    lines.append("\\clearpage")
    lines.append("\\coursesection{%s}" % tex_escape_name(course_name))
    for teacher, fn in files:
        subdir = "%s/%s/%s/" % (src_type, course_name, teacher) if teacher else "%s/%s/" % (src_type, course_name)
        lines.append("\\renewcommand{\\PaperTitlePrefix}{%s}" %
                     paper_title_prefix(course_name, teacher, fn))
        lines.append("\\subimport{%s}{%s}" % (subdir, fn))
        lines.append("\\clearpage")
    lines.append("\\end{document}")
    return "\n".join(lines) + "\n"


def compile_pdf(tex_content):
    """Compile tex_content in a private per-run directory.

    Returns (ok, pdf_path_or_None, workdir). ok only when both XeLaTeX passes
    exited 0, the PDF exists with a valid header and the log has no LaTeX
    errors; nothing is published here (CM-01/CM-02).
    """
    BUILD_DIR.mkdir(parents=True, exist_ok=True)
    workdir = BUILD_DIR / ("run-%s-%s" % (time.strftime("%Y%m%d-%H%M%S"),
                                          uuid.uuid4().hex[:8]))
    workdir.mkdir(parents=True)
    tex = workdir / "__compile_temp.tex"
    tex.write_text(tex_content, encoding="utf-8")
    pdf = workdir / "__compile_temp.pdf"
    log = workdir / "__compile_temp.log"
    ok = True
    completed = 0
    for _ in range(2):
        try:
            r = subprocess.run(
                [XELATEX, "-interaction=scrollmode", "-halt-on-error",
                 "-output-directory", str(workdir), tex.name],
                cwd=ROOT_DIR,
                capture_output=True,
                timeout=1200,
            )
        except (OSError, subprocess.SubprocessError) as e:
            print("xelatex invocation failed: %s: %s" % (type(e).__name__, e),
                  file=sys.stderr)
            ok = False
            break
        if r.returncode != 0:
            print("xelatex pass %d exited with %d" % (completed + 1, r.returncode),
                  file=sys.stderr)
            ok = False
            break
        completed += 1
    errors = []
    if log.exists():
        errors = [l for l in log.read_text(encoding="utf-8", errors="replace").splitlines()
                  if l.startswith("!")]
    produced = pdf.exists() and pdf.stat().st_size > 0
    if produced:
        with pdf.open("rb") as fh:
            produced = fh.read(5) == b"%PDF-"
    if ok and completed == 2 and produced and not errors:
        return True, pdf, workdir
    print("\n*** LaTeX errors ***", file=sys.stderr)
    for e in errors[:20]:
        print(e, file=sys.stderr)
    if len(errors) > 20:
        print("  ... and %d more" % (len(errors) - 20), file=sys.stderr)
    print("PDF not produced for this build.", file=sys.stderr)
    return False, None, workdir


def main():
    global XELATEX
    XELATEX = find_xelatex()

    BUILD_DIR.mkdir(parents=True, exist_ok=True)
    EXAMPLE_DIR.mkdir(parents=True, exist_ok=True)

    affected = affected_courses(git_changed_files())
    if affected is not None:
        if not affected:
            print("No changed courses, nothing to do.")
            return
        for src, course in sorted(affected, key=lambda x: (x[0], natural_key(x[1]))):
            print("changed: %s/%s" % (src, course))

    categories = {"exam": "往年题", "homework": "作业题"}
    total_ok = 0
    total_fail = 0

    for src_type in ("exam", "homework"):
        src_dir = ROOT_DIR / src_type
        if not src_dir.is_dir():
            continue
        category = categories[src_type]
        print(">>> Compiling %s..." % src_type)
        dirs = sorted([d for d in src_dir.iterdir() if d.is_dir()])
        for d in dirs:
            if affected is not None and (src_type, d.name) not in affected:
                continue
            files = get_tex_files(d)
            if not files:
                continue

            tex_q = generate_tex(src_type, d.name, files, False)
            pdf_q = EXAMPLE_DIR / ("%s%s-题目.pdf" % (d.name, category))
            tex_s = generate_tex(src_type, d.name, files, True)
            pdf_s = EXAMPLE_DIR / ("%s%s-解析.pdf" % (d.name, category))

            staged = []
            pair_ok = True
            for label, tex, dst in (("题目", tex_q, pdf_q), ("解析", tex_s, pdf_s)):
                print("  [%s] %s compiling..." % (d.name, label), end=" ", flush=True)
                ok, built, workdir = compile_pdf(tex)
                if ok:
                    print("OK")
                    staged.append((built, dst, workdir))
                else:
                    print("FAILED")
                    pair_ok = False
                    shutil.rmtree(workdir, ignore_errors=True)
            if pair_ok:
                try:
                    published = publish_files([(built, dst) for built, dst, _workdir in staged], BUILD_DIR)
                    for dst in published:
                        print("  [%s] %s OK" % (d.name, dst.name))
                except OSError as exc:
                    print("  [%s] publish failed: %s" % (d.name, exc), file=sys.stderr)
                    pair_ok = False
            for _built, _dst, workdir in staged:
                shutil.rmtree(workdir, ignore_errors=True)
            if pair_ok:
                total_ok += 2
            else:
                total_fail += 2
        print()

    print("=" * 50)
    print("  Done! Exam + Homework: %d OK, %d FAILED" % (total_ok, total_fail))
    print("=" * 50)
    return int(total_fail > 0)


if __name__ == "__main__":
    raise SystemExit(main())
