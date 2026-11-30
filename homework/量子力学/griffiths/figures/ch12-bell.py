"""重绘Classical角动量模型与Quantum单态的相关函数。

依赖 NumPy、Matplotlib；采用工程公共绘图样式。
输出 第12章-跋-fig01.pdf；无论从哪个目录运行，输出位置均相同。
"""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import sys
PROJECT = next(p for p in Path(__file__).resolve().parents if (p / 'preamble.py').is_file())
sys.path.insert(0, str(PROJECT))
from preamble import apply_style, save_figure, style_3d
apply_style()


def classical_correlation(angle):
    """返回几何夹角对应的Classical相关；输入须位于 [-pi, pi]。"""
    angle = np.asarray(angle, dtype=float)
    if not np.all(np.isfinite(angle)) or np.any(np.abs(angle) > np.pi + 1e-14):
        raise ValueError("夹角必须为 [-π, π] 内的有限实数。")
    return -1.0 + 2.0 * np.abs(angle) / np.pi


def make_figure():
    angle = np.linspace(-np.pi, np.pi, 1201)
    fig, ax = plt.subplots(figsize=(6.8, 4.5), layout="constrained")
    ax.plot(angle, classical_correlation(angle), color="#2868a5", lw=2,
            label=r"Classical: $-1+2|\eta|/\pi$")
    ax.plot(angle, -np.cos(angle), color="#be432d", lw=2, ls="--",
            label=r"Spin singlet: $-\cos\eta$")
    crossings = np.array([-np.pi, -np.pi/2, 0, np.pi/2, np.pi])
    ax.scatter(crossings, -np.cos(crossings), s=24, color="#202020", zorder=4)
    ax.set_xticks(crossings, [r"$-\pi$", r"$-\pi/2$", r"$0$", r"$\pi/2$", r"$\pi$"])
    ax.set_yticks([-1, -.5, 0, .5, 1])
    ax.set(xlim=(-np.pi-.07, np.pi+.07), ylim=(-1.08, 1.08),
           xlabel=r"Angle $\eta$", ylabel=r"Correlation $P$")
    ax.grid(alpha=.2)
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.31), ncol=1, frameon=False)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)
    output = Path(__file__).resolve().parent / "第12章-跋-fig01.pdf"
    save_figure(fig, output, close=False)
    plt.close(fig)
    print(output)
    return output


if __name__ == "__main__":
    make_figure()
