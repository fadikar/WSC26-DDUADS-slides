# Slides for the Winter Simulation Conference 2026

DMDU with Computationally Expensive Models: HIV Prevention as a Case Study

The slides are visible [here](https://fadikar.com/WSC26-DMDU-slides/#/title-slide)

## Build

```bash
quarto render
```

Output goes to `docs/` (served by GitHub Pages from `main` / `docs`).

Styling: `theme/custom.css` is shared with
[DMDU-2026-slides](https://github.com/fadikar/DMDU-2026-slides) and kept
identical. Changes specific to this deck go in `theme/wsc.css`.

Title-slide background: save the photo as `figures/title-background.jpg` and
uncomment the `title-slide-attributes` block in `index.qmd`.

## Export PDF

Export the current rendered slides with Chrome's CSS page size preserved:

```bash
uv run --with websockets python render_pdf.py
```

Rebuild the Quarto deck first and then export:

```bash
uv run --with websockets python render_pdf.py --rebuild
```

Output: `docs/WSC26-DMDU-slides.pdf`. The script uses Quarto's headless
Chrome when available, falling back to installed Google Chrome/Chromium.
Pass `--chrome /path/to/chrome` to select an executable explicitly.
