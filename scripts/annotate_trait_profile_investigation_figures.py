"""Ensure trait-profile investigation figures have non-redundant specificity labels."""

from __future__ import annotations

from pathlib import Path
from typing import Any, cast

from PIL import Image, ImageDraw, ImageFont, PngImagePlugin

from mtp.figure_specificity import FIGURE_LABELS

REPO_ROOT = Path(__file__).resolve().parents[1]
FIGURE_ROOT = REPO_ROOT / "trait-visualization" / "trait-profile-investigation"
FOOTER_LINE_COLOR = (203, 213, 225)
TOP_LABEL_FOLDERS: set[str] = set()
UNLABELED_FOLDERS = {
    "PD-cellulose",
    "anatomical-15site-cooccurrence",
    "anatomical-15site-tier1-2-subject-controls",
    "six-shared-traits",
    "taxa-coverage",
    "taxa-coverage-tier1-2-subject-controls",
    "taxa-oxygen-switches",
}
UNLABELED_FIGURES = {
    Path("profile_enrichment_guild_assignment_summary.png"),
    Path("trait_profile_paired_contrast_infographic.png"),
}


def load_font(label: str, max_width: int) -> ImageFont.FreeTypeFont | ImageFont.ImageFont:
    """Load a font sized to keep label text within the image width."""
    scratch = ImageDraw.Draw(Image.new("RGB", (1, 1)))
    font: ImageFont.FreeTypeFont | ImageFont.ImageFont
    for size in range(28, 13, -1):
        try:
            font = ImageFont.truetype("arial.ttf", size)
        except OSError:
            font = ImageFont.load_default()
        bbox = scratch.textbbox((0, 0), label, font=font)
        if bbox[2] <= max_width:
            return font
    return ImageFont.load_default()


def is_footer_separator_row(row: list[tuple[int, int, int]]) -> bool:
    """Return whether a sampled row matches the old appended footer separator."""
    matching = 0
    for pixel in row:
        if all(abs(pixel[index] - FOOTER_LINE_COLOR[index]) <= 2 for index in range(3)):
            matching += 1
    return matching / len(row) > 0.8


def crop_footer(image: Image.Image) -> tuple[Image.Image, bool]:
    """Remove the old bottom guild-specificity footer, if present."""
    rgb = image.convert("RGB")
    width, height = rgb.size
    step = max(1, width // 500)
    for y in range(max(0, height - 250), height):
        row = [cast(tuple[int, int, int], rgb.getpixel((x, y))) for x in range(0, width, step)]
        if is_footer_separator_row(row):
            return rgb.crop((0, 0, width, y)), True
    return rgb, False


def add_top_label(image: Image.Image, label: str) -> Image.Image:
    """Add a top guild-specificity band for legacy figures lacking title labels."""
    width, height = image.size
    text_x = max(18, int(width * 0.018))
    font = load_font(label, width - (text_x * 2))
    scratch = ImageDraw.Draw(Image.new("RGB", (1, 1)))
    text_bbox = cast(tuple[int, int, int, int], scratch.textbbox((0, 0), label, font=font))
    text_height = text_bbox[3] - text_bbox[1]
    band_height = max(56, text_height + 30)

    output = Image.new("RGB", (width, height + band_height), "white")
    output.paste(image, (0, band_height))
    draw = ImageDraw.Draw(output)
    text_y = max(12, (band_height - text_height) // 2)
    draw.text((text_x, text_y), label, fill=(71, 85, 105), font=font)
    draw.rectangle((0, band_height - 1, width, band_height), fill=FOOTER_LINE_COLOR)
    return output


def process_figure(relative_path: Path, label: str) -> str:
    """Remove footer labels and add top labels only for legacy figure folders."""
    path = FIGURE_ROOT / relative_path
    needs_top_label = relative_path.parts[0] in TOP_LABEL_FOLDERS
    with Image.open(path) as source:
        dpi = source.info.get("dpi")
        existing_top_label = source.info.get("guild_specific_top_label")
        cropped, removed_footer = crop_footer(source)

    changed = removed_footer
    output = cropped
    if needs_top_label and existing_top_label != label:
        output = add_top_label(output, label)
        changed = True

    if not changed:
        return "unchanged"

    metadata = PngImagePlugin.PngInfo()
    if needs_top_label:
        metadata.add_text("guild_specific_top_label", label)
    save_kwargs: dict[str, Any] = {"pnginfo": metadata}
    if dpi:
        save_kwargs["dpi"] = dpi
    output.save(path, **save_kwargs)
    if removed_footer and needs_top_label:
        return "removed footer and added top label"
    if removed_footer:
        return "removed footer"
    return "added top label"


def main() -> None:
    existing_figures = {
        path.relative_to(FIGURE_ROOT)
        for path in FIGURE_ROOT.rglob("*.png")
        if path.relative_to(FIGURE_ROOT).parts[0] not in UNLABELED_FOLDERS
    }
    labelable_figures = existing_figures - UNLABELED_FIGURES
    missing_labels = sorted(labelable_figures - set(FIGURE_LABELS))
    stale_labels = sorted(set(FIGURE_LABELS) - labelable_figures)
    if missing_labels or stale_labels:
        messages = []
        if missing_labels:
            messages.append(
                "Missing guild-specificity labels for: "
                + ", ".join(path.as_posix() for path in missing_labels)
            )
        if stale_labels:
            messages.append(
                "Labels refer to missing figures: "
                + ", ".join(path.as_posix() for path in stale_labels)
            )
        raise ValueError("; ".join(messages))

    updated = 0
    for relative_path, label in sorted(FIGURE_LABELS.items()):
        status = process_figure(relative_path, label)
        if status != "unchanged":
            updated += 1
        print(f"{status}: {relative_path.as_posix()}")
    print(f"Updated {updated} figure(s).")


if __name__ == "__main__":
    main()
