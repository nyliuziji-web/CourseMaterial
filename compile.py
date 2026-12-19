import argparse
import glob
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
import uuid
from pathlib import Path

ROOT_DIR = Path(__file__).resolve().parent
BUILD_DIR = ROOT_DIR / "build"

XELATEX = None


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


def natural_key(s):
    return re.sub(r'(\d+)', lambda m: m.group(1).zfill(10), s)


def tex_escape_name(s):
    return (str(s).replace("\\", r"\textbackslash{}")
            .replace("&", r"\&")
            .replace("%", r"\%")
            .replace("#", r"\#")
            .replace("_", r"\_"))


def paper_title_prefix(course_name, teacher, stem):
    if course_name and stem.startswith(course_name + "-"):
        return ""
    parts = [part for part in (course_name, teacher) if part]
    if not parts:
        return ""
    return tex_escape_name("-".join(parts)) + "-"


def get_tex_files(directory):
    """Return list of (teacher, stem), grouped by teacher then natural stem order.

    Scans the directory's immediate subdirectories (teacher folders).
    If .tex files exist directly in `directory` (no teacher subfolder),
    they are listed with teacher="".
    """
    result = []
    # Level-1 .tex files (no teacher subfolder)
    for f in sorted(directory.glob("*.tex"), key=lambda x: natural_key(x.stem)):
        if f.stem.startswith("_") or f.stem.startswith("."):
            continue
        result.append(("", f.stem))
    # Level-2 .tex files (inside teacher subfolders), grouped by teacher
    for sub in sorted(directory.iterdir(), key=lambda x: natural_key(x.name)):
        if not sub.is_dir():
            continue
        for f in sorted(sub.glob("*.tex"), key=lambda x: natural_key(x.stem)):
            if f.stem.startswith("_") or f.stem.startswith("."):
                continue
            result.append((sub.name, f.stem))
    return result


def get_courses(src_dir):
    courses = []
    for d in sorted(src_dir.iterdir(), key=lambda x: natural_key(x.name)):
        if not d.is_dir():
            continue
        files = get_tex_files(d)
        if files:
            courses.append((d.name, files))
    return courses


def generate_tex(courses, selected, src_type, show_solutions, toc):
    lines = [
        "% Auto-generated",
        "\\documentclass[10pt,a4paper]{ctexart}",
        "\\input{preamble.tex}",
    ]
    if show_solutions:
        lines.append("\\ShowSolutionstrue")
    lines.append("\\begin{document}")
    if toc:
        lines.append("\\tableofcontents")
        lines.append("\\clearpage")
    for ci, (cname, files) in enumerate(courses):
        if not any(c == ci for c, _ in selected):
            continue
        lines.append("\\coursesection{%s}" % tex_escape_name(cname))
        all_selected = any(c == ci and i is None for c, i in selected)
        for ji, (teacher, fn) in enumerate(files):
            if not (all_selected or any(c == ci and (i is None or i == ji) for c, i in selected)):
                continue
            subdir = "%s/%s/%s/" % (src_type, cname, teacher) if teacher else "%s/%s/" % (src_type, cname)
            lines.append("\\renewcommand{\\PaperTitlePrefix}{%s}" %
                         paper_title_prefix(cname, teacher, fn))
            lines.append("\\subimport{%s}{%s}" % (subdir, fn))
            lines.append("\\clearpage")
    lines.append("\\end{document}")
    return "\n".join(lines) + "\n"


# xelatex 偶发的 I/O/编码类失败（多为残留 .aux/.toc 或进程被强杀导致），
# 与源码无关，重试一次即可；源码错误不会命中这些特征。
TRANSIENT_ERROR = ("invalid character", "File ended while scanning")

XELATEX_TIMEOUT = 1200  # seconds per pass


def _read_errors(log):
    """Return the list of LaTeX error lines from a .log file."""
    if not log.exists():
        return []
    return [l.rstrip() for l in
            log.read_text(encoding="utf-8", errors="replace").splitlines()
            if l.startswith("! ")]


def _report_errors(errors, limit=15):
    seen = []
    for e in errors:
        if e not in seen:
            seen.append(e)
    print("\n*** LaTeX errors ***", file=sys.stderr)
    for e in seen[:limit]:
        print("  " + e, file=sys.stderr)
    if len(seen) > limit:
        print("  ... and %d more distinct errors" % (len(seen) - limit), file=sys.stderr)


def compile_pdf(tex_content):
    """Compile tex_content in a private per-run build directory.

    Every XeLaTeX pass is checked for exit status and timeout, and the result
    is only accepted when the requested passes actually ran, the PDF exists
    with a valid header and the log is free of LaTeX errors. Nothing is
    published here: the caller decides when to move the PDF into place.

    Returns (ok, pdf_path_or_None, workdir, errors). workdir is always a fresh
    BUILD_DIR/run-<id>/ directory owned by this invocation (CM-01/CM-02).
    """
    BUILD_DIR.mkdir(parents=True, exist_ok=True)
    run_id = time.strftime("%Y%m%d-%H%M%S") + "-" + uuid.uuid4().hex[:8]
    workdir = BUILD_DIR / ("run-" + run_id)
    pdf = workdir / "__compile_temp.pdf"
    log = workdir / "__compile_temp.log"
    for attempt in (1, 2):
        errors = []
        if workdir.exists():
            shutil.rmtree(workdir, ignore_errors=True)
        workdir.mkdir(parents=True)
        tex = workdir / "__compile_temp.tex"
        tex.write_text(tex_content, encoding="utf-8")

        ok = True
        completed = 0
        for _ in range(2):  # twice: toc / lastpage need a second pass
            try:
                r = subprocess.run(
                    [XELATEX, "-interaction=scrollmode", "-halt-on-error",
                     "-output-directory", str(workdir), tex.name],
                    cwd=ROOT_DIR,
                    capture_output=True,
                    timeout=XELATEX_TIMEOUT,
                )
            except (OSError, subprocess.SubprocessError) as e:
                errors = ["could not run xelatex: %s: %s" % (type(e).__name__, e)]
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

        errors.extend(_read_errors(log))
        produced = pdf.exists() and pdf.stat().st_size > 0
        if produced:
            with pdf.open("rb") as fh:
                produced = fh.read(5) == b"%PDF-"
        if ok and completed == 2 and produced and not errors:
            return True, pdf, workdir, []
        if attempt == 1 and any(t in e for e in errors for t in TRANSIENT_ERROR):
            print("retrying with a clean aux/toc...", file=sys.stderr)
            continue
        break

    if not errors:
        errors = ["xelatex did not produce a valid PDF"]
    _report_errors(errors)
    print("PDF not published.", file=sys.stderr)
    return False, None, workdir, errors


def publish_files(files, build_dir):
    backup_dir = Path(tempfile.mkdtemp(prefix="publish-", dir=build_dir))
    previous = {}
    published = []
    keep_backup = False
    try:
        for index, (_source, destination) in enumerate(files):
            if os.path.lexists(destination):
                backup = backup_dir / str(index)
                shutil.copy2(destination, backup, follow_symlinks=False)
                previous[destination] = backup
        for source, destination in files:
            os.replace(source, destination)
            published.append(destination)
    except BaseException:
        recovery_error = None
        for destination in reversed(published):
            try:
                if destination in previous:
                    os.replace(previous[destination], destination)
                else:
                    destination.unlink()
            except OSError as exc:
                recovery_error = exc
        if recovery_error is not None:
            keep_backup = True
            raise OSError("Could not restore the previous outputs. Backups: %s" % backup_dir) from recovery_error
        raise
    finally:
        if not keep_backup:
            shutil.rmtree(backup_dir, ignore_errors=True)
    return published


def read_input(prompt, default=""):
    v = input(prompt).strip()
    return v if v else default


def open_file(path):
    try:
        if sys.platform == "win32":
            os.startfile(path)
        elif sys.platform == "darwin":
            subprocess.run(["open", str(path)], check=False)
        else:
            subprocess.run(["xdg-open", str(path)], check=False)
    except Exception:
        pass


def valid_choice(ci, fi, courses):
    """True when the 0-based course (and optional 0-based file) index exists."""
    if not 0 <= ci < len(courses):
        return False
    if fi is not None and not 0 <= fi < len(courses[ci][1]):
        return False
    return True


def resolve_cli_selection(course_args, file_args, courses):
    """Parse -c/-f selectors with the same bounds checks as the interactive
    prompt; any invalid value rejects the whole selection before main.tex is
    generated (CM-04)."""
    errors = []
    selected = []
    for c in course_args or []:
        if valid_choice(c - 1, None, courses):
            selected.append((c - 1, None))
        else:
            errors.append("course %d out of range 1..%d" % (c, len(courses)))
    for raw in file_args or []:
        m = re.match(r"^(\d+)\.(\d+)$", raw)
        if not m:
            errors.append("invalid file selector %r (expected COURSE.ITEM)" % raw)
            continue
        ci, fi = int(m.group(1)) - 1, int(m.group(2)) - 1
        if not valid_choice(ci, fi, courses):
            errors.append("file selector %r out of range" % raw)
        else:
            selected.append((ci, fi))
    if errors:
        for e in errors:
            print("Error: %s" % e, file=sys.stderr)
        print("Nothing was generated; existing PDFs are unchanged.", file=sys.stderr)
        sys.exit(1)
    if not selected:
        print("Error: no valid selection.", file=sys.stderr)
        sys.exit(1)
    return selected

def main(argv=None):
    global XELATEX
    parser = argparse.ArgumentParser(description="Compile course material TeX files to PDF")
    parser.add_argument("-m", "--mode", choices=["exam", "homework"], help="Source type")
    parser.add_argument("-c", "--course", type=int, nargs="*", help="Course number(s), e.g. -c 1 or -c 1 2 3")
    parser.add_argument("-f", "--file", type=str, nargs="*", help="File selector per course, e.g. -f 1.2 1.3")
    parser.add_argument("-a", "--answer", choices=["q", "s", "b"], default=None,
                        help="q=questions only, s=solutions only, b=both "
                             "(default: asked interactively; b in non-interactive runs)")
    parser.add_argument("--toc", action=argparse.BooleanOptionalAction, default=None,
                        help="Include table of contents (default: on; use --no-toc to disable)")
    parser.add_argument("-o", "--output", default="compiled", help="Output filename (without .pdf)")
    parser.add_argument("--no-open", action="store_true", help="Do not open the PDF after compiling")
    args = parser.parse_args(argv)

    if args.mode:
        mode = args.mode
    else:
        mode = read_input("Mode [E/H, Enter=E]: ", "E").lower()
        mode = "homework" if mode == "h" else "exam"
    src_type = "homework" if mode in ("h", "homework") else "exam"
    src_dir = ROOT_DIR / src_type

    if not src_dir.is_dir():
        print("Error: %s directory not found." % src_type, file=sys.stderr)
        sys.exit(1)

    courses = get_courses(src_dir)
    if not courses:
        print("Error: no tex files found.", file=sys.stderr)
        sys.exit(1)

    # Explicit -a wins; otherwise the non-interactive default is b and the
    # interactive prompt asks (CM-07).
    if args.answer is not None:
        ans = args.answer
    elif args.mode:
        ans = "b"
    else:
        while True:
            ans = read_input("Answer mode [q/s/b, Enter=b]: ", "b").lower()
            if ans in ("q", "s", "b"):
                break
            print("Invalid input, try again.")
    show_sol = ans in ("s", "b")
    both = ans == "b"

    for i, (cname, files) in enumerate(courses, 1):
        print("  %d. %s" % (i, cname))
        for j, (teacher, fn) in enumerate(files, 1):
            label = ("%s/%s" % (teacher, fn)) if teacher else fn
            print("      %d.%d %s" % (i, j, label))

    if args.course or args.file:
        selected = resolve_cli_selection(args.course, args.file, courses)
    else:
        while True:
            sel_raw = input("Selection (e.g. 5 or 4,5.2): ").strip()
            if not sel_raw:
                print("Invalid input, try again.")
                continue
            parts = [p.strip() for p in sel_raw.split(",")]
            selected = []
            valid = True
            for p in parts:
                m = re.match(r"^(\d+)\.(\d+)$", p)
                if m:
                    ci = int(m.group(1)) - 1
                    fi = int(m.group(2)) - 1
                    if valid_choice(ci, fi, courses):
                        selected.append((ci, fi))
                    else:
                        valid = False
                        break
                elif re.match(r"^\d+$", p):
                    ci = int(p) - 1
                    if valid_choice(ci, None, courses):
                        selected.append((ci, None))
                    else:
                        valid = False
                        break
                else:
                    valid = False
                    break
            if valid and selected:
                break
            print("Invalid input, try again.")

    if args.toc is None:
        if args.mode:
            toc = True                      # 默认加目录
        else:
            toc = read_input("Table of contents [Y/n, Enter=y]: ", "y").lower() not in ("n", "no")
    else:
        toc = args.toc

    if args.mode:
        out_name = args.output
    else:
        out_name = read_input("Output filename [Enter=compiled]: ", "compiled")
    if out_name.lower().endswith(".pdf"):
        out_name = out_name[:-4]
    if not out_name.strip() or out_name in (".", "..") or any(c in out_name for c in "/\\:\0"):
        parser.error("output must be a filename")

    XELATEX = find_xelatex()
    print("Using:", XELATEX)
    print()

    if both:
        jobs = [(False, "questions", "-questions"), (True, "solutions", "-solutions")]
    else:
        jobs = [(show_sol, "solutions" if show_sol else "questions", "")]

    staged = []            # (pdf, destination, workdir) compiled but not published
    failed = []
    main_tex = None

    for sol, label, suffix in jobs:
        print("Compiling %s..." % label, end=" ", flush=True)
        tex = generate_tex(courses, selected, src_type, sol, toc)
        ok, pdf, workdir, _errors = compile_pdf(tex)
        if ok:
            print("OK")
            staged.append((pdf, BUILD_DIR / ("%s%s.pdf" % (out_name, suffix)), workdir))
        else:
            print("FAILED")
            failed.append("%s%s" % (out_name, suffix))
            shutil.rmtree(workdir, ignore_errors=True)
        if main_tex is None:
            main_tex = tex

    outputs = []
    if staged and not failed:
        try:
            source = staged[0][2] / "main.tex"
            source.write_text(main_tex, encoding="utf-8")
            files = [(pdf, dst) for pdf, dst, _workdir in staged]
            publish_files(files + [(source, ROOT_DIR / "main.tex")], BUILD_DIR)
            outputs = [dst for _pdf, dst in files]
        except OSError as exc:
            print("Error: cannot publish compilation outputs: %s" % exc, file=sys.stderr)
            failed.append(out_name)
    elif failed:
        print("\nNo PDF was replaced; the previous versions are unchanged.", file=sys.stderr)
    for _pdf, _dst, workdir in staged:
        shutil.rmtree(workdir, ignore_errors=True)

    if outputs and not failed:
        print()
        print("Compilation finished.")
        for f in outputs:
            print("  %s" % f)
        if not args.no_open:
            open_file(outputs[0])
    else:
        print("Compilation failed.", file=sys.stderr)

    if failed:
        sys.exit(1)


if __name__ == "__main__":
    try:
        main()
    except EOFError:
        print("Error: input ended before compilation.", file=sys.stderr)
        sys.exit(1)
