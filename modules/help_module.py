"""
Help page. The text is that of docs/, so that the app and GitHub say the same.
"""
import re
from pathlib import Path
from typing import Dict

import streamlit as st

DOCS = Path(__file__).parent.parent / "docs"
GUIDES = {"📘 User Guide": "USER_GUIDE.md", "🚀 Quick Start": "QUICK_START.md",
          "💻 Installation": "INSTALLATION.md", "⌨️ Command line": "COMMAND_LINE.md"}


def split_sections(text: str, level: int) -> Dict[str, str]:
    """Text under each heading of one level. Text before the first heading has the key ''"""
    sections, title, in_code = {'': []}, '', False
    for line in text.splitlines():
        if line.startswith("```"):
            in_code = not in_code
        heading = None if in_code else re.fullmatch("#" * level + r" (.+)", line)
        if heading:
            title = heading[1]
            sections[title] = []
        else:
            sections[title].append(line)
    return {title: "\n".join(lines).strip() for title, lines in sections.items()}


def render_expanders(text: str) -> None:
    """Every ### heading as an expander"""
    for title, body in split_sections(text, 3).items():
        if title:
            with st.expander(title):
                st.markdown(body)
        elif body:
            st.markdown(body)


def render_help_page():
    """Render the help page"""
    st.header("📚 Help & Documentation")

    guide = split_sections((DOCS / "USER_GUIDE.md").read_text(encoding="utf-8"), 2)
    quick_start = split_sections((DOCS / "QUICK_START.md").read_text(encoding="utf-8"), 1)

    tabs = st.tabs(["🚀 Quick Start", "📖 Pages", "⚙️ Default Settings", "📁 File Formats", "❓ FAQ",
                    "🔧 Troubleshooting", "📥 Download Docs"])
    with tabs[0]:
        st.markdown(quick_start["sRNAtlas Quick Start"])
    with tabs[1]:
        render_expanders(guide["Pages"])
    with tabs[2]:
        st.markdown(guide["Default settings"])
    with tabs[3]:
        st.markdown(guide["File formats"])
    with tabs[4]:
        render_expanders(guide["FAQ"])
    with tabs[5]:
        render_expanders(guide["Troubleshooting"])
    with tabs[6]:
        render_download_docs()


def render_download_docs():
    """Render documentation download section"""
    for label, name in GUIDES.items():
        st.download_button(label, (DOCS / name).read_text(encoding="utf-8"), name, "text/markdown", key=f"doc_{name}")
