# Visual guide

A cover and seven plates (`guide.tex`, `guide.pdf`) for *Rotation and Returns in an Aging Spring* (`../main.tex`).
The images in `pages/` are rendered from the PDF at 180 dpi and shown in the paper's README.

- `make update` rebuilds the PDF and the images in the Nix shell of `../toolchain/flake.nix`.
- `make check` rebuilds them in a temporary directory and compares every file byte for byte.

Computed curves are read from `../figures/data`. All other curves are drawn from the formulas in the paper.
The panels say which drawings are exact, schematic or numerical, and which results are taken from the paper without proof.
