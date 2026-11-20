#!/usr/bin/env python3
from __future__ import annotations

import argparse
import base64
import html
import re
import sys
from pathlib import Path

FALLBACK_IMAGES = {
    "figures/fig5_segmented_genome_coverage_and_identity.png": "figures/fig5_genome_coverage_and_identity.png",
    "figures/fig6_diagnostic_snvs.png": "figures/fig6_diagnostic_polymorphisms.png",
}

def parse_frontmatter(md_text: str) -> tuple[dict[str, str], str]:
    meta: dict[str, str] = {}
    if not md_text.startswith("---\n"):
        return meta, md_text
    end_idx = md_text.find("\n---\n", 4)
    if end_idx == -1:
        return meta, md_text
    raw_meta = md_text[4:end_idx]
    body = md_text[end_idx + 5 :]
    for line in raw_meta.splitlines():
        if ":" in line:
            key, val = line.split(":", 1)
            meta[key.strip()] = val.strip().strip('"').strip("'")
    return meta, body

def format_inline(text: str) -> str:
    code_spans: list[str] = []
    def stash_code(match: re.Match[str]) -> str:
        code_spans.append(f"<code>{html.escape(match.group(1))}</code>")
        return f"\x00CODE{len(code_spans) - 1}\x00"
    text = re.sub(r"`([^`]+)`", stash_code, text)
    text = html.escape(text)
    text = re.sub(r"\*\*([^*]+)\*\*", r"<strong>\1</strong>", text)
    text = re.sub(r"\*([^*]+)\*", r"<em>\1</em>", text)
    for idx, span in enumerate(code_spans):
        text = text.replace(f"\x00CODE{idx}\x00", span)
    return text

def resolve_image_src(rel_path: str, base_dir: Path, embed: bool) -> str:
    img_path = (base_dir / rel_path).resolve()
    if not img_path.exists() and rel_path in FALLBACK_IMAGES:
        alt_path = (base_dir / FALLBACK_IMAGES[rel_path]).resolve()
        if alt_path.exists():
            img_path = alt_path
    if not embed or not img_path.exists():
        if not img_path.exists():
            print(f"[WARN] Image not yet found (keeping relative link): {rel_path}", file=sys.stderr)
        return rel_path
    encoded = base64.b64encode(img_path.read_bytes()).decode("ascii")
    mime = "image/svg+xml" if img_path.suffix.lower() == ".svg" else "image/png"
    return f"data:{mime};base64,{encoded}"

def compile_markdown_to_html(md_path: Path, css_path: Path | None, embed_images: bool = True) -> str:
    raw_text = md_path.read_text(encoding="utf-8")
    meta, body = parse_frontmatter(raw_text)
    base_dir = md_path.parent
    blocks = [b.strip() for b in re.split(r"\n\s*\n", body.strip()) if b.strip()]
    html_parts: list[str] = []
    idx = 0
    while idx < len(blocks):
        block = blocks[idx]
        if block.startswith("## "):
            html_parts.append(f"<h2>{format_inline(block[3:].strip())}</h2>")
            idx += 1
            continue
        if block.startswith("# "):
            html_parts.append(f"<h1>{format_inline(block[2:].strip())}</h1>")
            idx += 1
            continue
        img_match = re.match(r"^!\[([^\]]*)\]\(([^)]+)\)$", block)
        if img_match:
            alt_txt, rel_src = img_match.group(1), img_match.group(2)
            src_uri = resolve_image_src(rel_src, base_dir, embed=embed_images)
            caption_html = ""
            if idx + 1 < len(blocks) and re.match(r"^(\*\*Figure|\*Figure|Figure\s+\d+)", blocks[idx + 1]):
                caption_html = f"<figcaption>{format_inline(blocks[idx + 1].replace(chr(10), ' '))}</figcaption>"
                idx += 2
            else:
                idx += 1
            html_parts.append(
                f'<figure>\n  <img src="{src_uri}" alt="{html.escape(alt_txt)}" loading="lazy" />\n  {caption_html}\n</figure>'
            )
            continue
        para = format_inline(" ".join(line.strip() for line in block.splitlines()))
        html_parts.append(f"<p>{para}</p>")
        idx += 1

    css_text = css_path.read_text(encoding="utf-8") if css_path and css_path.exists() else ""
    title = html.escape(meta.get("title", "Shamonda Virus Phylogenetic Report"))
    author = html.escape(meta.get("author", ""))
    date_str = html.escape(meta.get("date", ""))
    header_lines = [f"<h1>{title}</h1>"]
    if author:
        header_lines.append(f'<div class="author">{author}</div>')
    if date_str:
        header_lines.append(f'<div class="date">{date_str}</div>')
    body_joined = "\n\n".join(html_parts)
    return f"""<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="utf-8" />
  <meta name="viewport" content="width=device-width, initial-scale=1" />
  <title>{title}</title>
  <style>
{css_text}
  </style>
</head>
<body>
  <header class="report-header">
    {"".join(header_lines)}
  </header>
  <main>
{body_joined}
  </main>
</body>
</html>
"""

def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--md", default="report_shamonda_ucd.md")
    parser.add_argument("--css", default="report_style.css")
    parser.add_argument("--out", default="report_shamonda_ucd.html")
    parser.add_argument("--no-embed", action="store_true")
    args = parser.parse_args()
    html_doc = compile_markdown_to_html(Path(args.md).resolve(), Path(args.css).resolve(), embed_images=not args.no_embed)
    out_path = Path(args.out).resolve()
    out_path.write_text(html_doc, encoding="utf-8")
    print(f"Wrote standalone HTML report -> {out_path}", file=sys.stderr)
    return 0

if __name__ == "__main__":
    sys.exit(main())
