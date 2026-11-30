import glob
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

import argparse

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


def get_tex_files(directory):
    """Return list of (teacher, stem) for all .tex files under directory.

    Scans the directory's immediate subdirectories (teacher folders).
    If .tex files exist directly in `directory` (no teacher subfolder),
    they are listed with teacher="".
    """
    result = []
    # Level-1 .tex files (no teacher subfolder)
    for f in directory.glob("*.tex"):
        if f.stem.startswith("_") or f.stem.startswith("."):
            continue
        result.append(("", f.stem))
    # Level-2 .tex files (inside teacher subfolders)
    for sub in sorted(directory.iterdir(), key=lambda x: natural_key(x.name)):
        if not sub.is_dir():
            continue
        for f in sub.glob("*.tex"):
            if f.stem.startswith("_") or f.stem.startswith("."):
                continue
            result.append((sub.name, f.stem))
    result.sort(key=lambda x: natural_key(x[1]))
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
        "\\documentclass[11pt,a4paper]{ctexart}",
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
        lines.append("\\coursesection{%s}" % cname)
        all_selected = any(c == ci and i is None for c, i in selected)
        for ji, (teacher, fn) in enumerate(files):
            if all_selected or any(c == ci and (i is None or i == ji) for c, i in selected):
                subdir = "%s/%s/%s/" % (src_type, cname, teacher) if teacher else "%s/%s/" % (src_type, cname)
                lines.append("\\subimport{%s}{%s}" % (subdir, fn))
                lines.append("\\clearpage")
    lines.append("\\end{document}")
    return "\n".join(lines) + "\n"


TEMP_PATTERNS = ("__compile_temp.*", "*.log", "*.aux", "*.out", "*.toc")

# xelatex 偶发的 I/O/编码类失败（多为残留 .aux/.toc 或进程被强杀导致），
# 与源码无关，重试一次即可；源码错误不会命中这些特征。
TRANSIENT_ERROR = ("invalid character", "File ended while scanning")


def _clean_temp():
    for pattern in TEMP_PATTERNS:
        for p in list(BUILD_DIR.glob(pattern)):
            try:
                p.unlink(missing_ok=True)
            except OSError:
                pass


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


def compile_pdf(tex_content, output_pdf):
    """Compile tex_content into output_pdf.

    Returns True only when a PDF was produced *and* the log is free of
    LaTeX errors. xelatex runs in scrollmode, so it happily emits a
    (incomplete) PDF after errors — silently accepting that is what made
    broken sources look like a successful build.
    """
    temp_tex = ROOT_DIR / "__compile_temp.tex"
    pdf = BUILD_DIR / "__compile_temp.pdf"

    for attempt in (1, 2):
        if attempt > 1:
            # 上一次的 .aux/.toc 可能来自别的文档或残缺（进程被强杀时最典型），
            # 重试前把它们清掉，避免把残渣误判成源码错误。
            for ext in (".aux", ".toc", ".out", ".log", ".pdf"):
                try:
                    (BUILD_DIR / ("__compile_temp" + ext)).unlink(missing_ok=True)
                except OSError:
                    pass
        temp_tex.write_text(tex_content, encoding="utf-8")
        for _ in range(2):  # twice: toc / lastpage need a second pass
            subprocess.run(
                [XELATEX, "-interaction=scrollmode",
                 "-output-directory", str(BUILD_DIR), "__compile_temp.tex"],
                cwd=ROOT_DIR,
                capture_output=True,
            )
        errors = _read_errors(BUILD_DIR / "__compile_temp.log")
        produced = pdf.exists()
        if produced and not errors:
            pdf.replace(output_pdf)
            return True
        if attempt == 1 and any(t in e for e in errors for t in TRANSIENT_ERROR):
            print("retrying with a clean aux/toc...", file=sys.stderr)
            continue
        break

    if not produced:
        _report_errors(errors)
        print("PDF not generated.", file=sys.stderr)
        return False
    _report_errors(errors)
    print("Kept the previous PDF, build failed: %s" % output_pdf, file=sys.stderr)
    return False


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


def wait_exit():
    print("Press Enter to exit...", end=" ", flush=True)
    if sys.platform == "win32":
        import msvcrt
        t0 = time.time()
        while time.time() - t0 < 5:
            if msvcrt.kbhit():
                msvcrt.getch()
                break
            time.sleep(0.1)
    else:
        import select
        try:
            select.select([sys.stdin], [], [], 5)
        except (InterruptedError, ValueError):
            pass

def main():
    global XELATEX
    XELATEX = find_xelatex()
    print("Using:", XELATEX)
    print()

    BUILD_DIR.mkdir(parents=True, exist_ok=True)

    # --- argparse ---
    parser = argparse.ArgumentParser(description="Compile course material TeX files to PDF")
    parser.add_argument("-m", "--mode", choices=["exam", "homework"], help="Source type")
    parser.add_argument("-c", "--course", type=int, nargs="*", help="Course number(s), e.g. -c 1 or -c 1 2 3")
    parser.add_argument("-f", "--file", type=str, nargs="*", help="File selector per course, e.g. -f 1.2 1.3")
    parser.add_argument("-a", "--answer", choices=["q", "s", "b"], default="b",
                        help="q=questions only, s=solutions only, b=both (default)")
    parser.add_argument("--toc", action=argparse.BooleanOptionalAction, default=None,
                        help="Include table of contents (default: on; use --no-toc to disable)")
    parser.add_argument("-o", "--output", default="compiled", help="Output filename (without .pdf)")
    parser.add_argument("--no-open", action="store_true", help="Do not open the PDF after compiling")
    args = parser.parse_args()

    if args.mode:
        mode = args.mode
    else:
        mode = read_input("Mode [E/H, Enter=E]: ", "E").lower()
        mode = "homework" if mode == "h" else "exam"
    src_type = "homework" if mode in ("h", "homework") else "exam"
    src_dir = ROOT_DIR / src_type

    if not src_dir.is_dir():
        print("Error: %s directory not found." % src_type, file=sys.stderr)
        if not args.mode:
            input("Press Enter to exit")
        sys.exit(1)

    courses = get_courses(src_dir)
    if not courses:
        print("Error: no tex files found.", file=sys.stderr)
        if not args.mode:
            input("Press Enter to exit")
        sys.exit(1)

    if args.answer:
        show_sol = args.answer in ("s", "b")
        both = args.answer == "b"
    else:
        ans = read_input("Answer mode [q/s/b, Enter=b]: ", "b").lower()
        show_sol = ans in ("s", "b")
        both = ans == "b"

    for i, (cname, files) in enumerate(courses, 1):
        print("  %d. %s" % (i, cname))
        for j, (teacher, fn) in enumerate(files, 1):
            label = ("%s/%s" % (teacher, fn)) if teacher else fn
            print("      %d.%d %s" % (i, j, label))

    if args.course or args.file:
        selected = []
        if args.course:
            for c in args.course:
                selected.append((c - 1, None))
        if args.file:
            for f in args.file:
                m = re.match(r"^(\d+)\.(\d+)$", f)
                if m:
                    selected.append((int(m.group(1)) - 1, int(m.group(2)) - 1))
        if not selected:
            print("Error: no valid selection.", file=sys.stderr)
            sys.exit(1)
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
                    if 0 <= ci < len(courses) and 0 <= fi < len(courses[ci][1]):
                        selected.append((ci, fi))
                    else:
                        valid = False
                        break
                elif re.match(r"^\d+$", p):
                    ci = int(p) - 1
                    if 0 <= ci < len(courses):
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
    if out_name.endswith(".pdf"):
        out_name = out_name[:-4]

    if both:
        jobs = [(False, "questions", "-questions"), (True, "solutions", "-solutions")]
    else:
        jobs = [(show_sol, "solutions" if show_sol else "questions", "")]

    outputs = []
    failed = []
    main_tex = None
    _clean_temp()          # 清理上一轮遗留的辅助文件（每次运行只做首尾两次）

    for sol, label, suffix in jobs:
        print("Compiling %s..." % label, end=" ", flush=True)
        tex = generate_tex(courses, selected, src_type, sol, toc)
        pdf = BUILD_DIR / ("%s%s.pdf" % (out_name, suffix))
        if compile_pdf(tex, pdf):
            print("OK")
            outputs.append(pdf)
        else:
            print("FAILED")
            failed.append(pdf)
        if main_tex is None:
            main_tex = tex

    if main_tex is not None:
        (ROOT_DIR / "main.tex").write_text(main_tex, encoding="utf-8")

    _clean_temp()
    temp_tex = ROOT_DIR / "__compile_temp.tex"
    if temp_tex.exists():
        temp_tex.unlink()

    if outputs:
        print()
        print("Compilation finished.")
        for f in outputs:
            print("  %s" % f)
        if not args.no_open:
            open_file(outputs[0])
    else:
        print("Compilation failed.", file=sys.stderr)

    wait_exit()
    if failed:
        sys.exit(1)


if __name__ == "__main__":
    main()
