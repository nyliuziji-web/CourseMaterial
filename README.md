<h1 align="center">📚 CourseMaterial</h1>
<p align="center"><b>PKU-PHYer 的课程资料库：往年题 · 作业 · 讲义资料</b></p>

## ✨ 有什么

| 内容 | 说明 | 来源 |
|------|------|------|
| 📝 **往年题解析** | 各课程真题解析 | 赛艇先生、同学回忆 |
| ✅ **作业详解** | 附完整推导步骤 | 同学提供 |
| 📖 **优质资料** | 讲义、笔记、复习资料 | 同学提供 |
| 🧩 **一键组卷** | 按课程按需组合、精美排版 | 项目自带 |

## 🚀 快速上手

直接点网页中上方的绿色按钮 Code，下载 zip 包。或者通过 git 下载（需要安装 git）

```bash
git clone https://github.com/nyliuziji-web/CourseMaterial # 下载
git pull # 更新
```

打开 `example/` 即可查看编译好的题目 / 解析 PDF！

自己组卷需要 Python 3.10 或更新版本和 XeLaTeX。Windows 下双击 `start.bat` 进入组卷菜单。也可以从终端运行：

```bash
python compile.py
```

组卷结果在 `build/`。`python compile.py --help` 可查看命令行选项。

## 🤝 贡献

发现错误 → 提 Issue；有新题目、资料或评测 → 提 PR（参照 `SKILL.md` 规范）。

推荐 AI 协作排版：直接让 agent 参照 `SKILL.md` 编写答案与源码。如果 AI 没有 OCR 解析能力，可以先用 [MinerU](https://mineru.net/OpenSourceTools/Extractor) 把 PDF 转 Markdown。

本项目仅用于个人学习交流，内容难免有错漏，敬请指正；版权归原作者所有，侵删。

---

<p align="center">
  <b>如果对你有帮助，欢迎 ⭐ Star ⭐ 或分享链接让更多同学看到</b>
</p>
