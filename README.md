# Rotation and Returns in an Aging Spring

[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25677197-blue.svg)](https://doi.org/10.5281/zenodo.25677197) · Originally published 2026-12-27 ([10.5281/zenodo.25677198](https://doi.org/10.5281/zenodo.25677198))

**The sharp 27/64 threshold and a reversal above it**

Tavis Rudd · December 2026 · [PDF](https://tavisrudd.github.io/rotation-and-returns/main.pdf) · [Visual guide (PDF)](https://tavisrudd.github.io/rotation-and-returns/visual_proof/guide.pdf) · [TeX source](main.tex) · [Verification](verification/README.md)

A mass on a weakening spring may keep returning home, or leave for good. Suppose the spring is stiff in one direction and soft in the other, and slowly turn those directions without changing either stiffness. Can the turning alone prevent every return? For planar springs that weaken as 1/t² with a fixed stiffness ratio, we prove the exact limit. If the spring must weaken in every direction, there is a fastest it can turn, and turning that fast is the best strategy. Over all ratios it raises the no-return threshold from 1/4 to 27/64, attained at a ratio of 9:1. The same ceiling holds for the stretched exponential, measured at its peak, as its aging exponent tends to zero. Above the threshold turning can backfire and produce more returns, while for strong, slowly aging springs it changes the count by at most a logarithmic term. At one special speed, the first return just above the threshold is timed by a clamped elastic beam. The spring turns out to be one example among several.

## Visual companion

Two springs have the same stiffnesses at every moment. Why does one bring the mass home and the other never? [Turning a spring's axes to prevent every return](https://tavisrudd.github.io/rotation-and-returns/visual_proof/guide.pdf) follows the answer in seven plates, from the puzzle to the 27/64 ceiling and the reversal above it. It covers planar springs with a fixed stiffness ratio that weaken in every direction, mainly under the inverse-square law. Each panel says whether it is a proof, an exact example, numerical evidence or a result taken from the paper.

[![Cover. A cone of planar stiffnesses with two paths from one point to the tip: a straight solid path for fixed axes and a dashed path that circles the axis for the fastest turning.](visual_proof/pages/page-1.png)](https://tavisrudd.github.io/rotation-and-returns/visual_proof/guide.pdf)

<p>
<a id="proof-thumbnails" name="proof-thumbnails"></a><a name="user-content-proof-thumbnails"></a>
<a href="https://tavisrudd.github.io/rotation-and-returns/visual_proof/guide.pdf#page=2"><img src="visual_proof/pages/page-2.png" width="110" alt="Go to proof plate 1"></a>
<a href="https://tavisrudd.github.io/rotation-and-returns/visual_proof/guide.pdf#page=3"><img src="visual_proof/pages/page-3.png" width="110" alt="Go to proof plate 2"></a>
<a href="https://tavisrudd.github.io/rotation-and-returns/visual_proof/guide.pdf#page=4"><img src="visual_proof/pages/page-4.png" width="110" alt="Go to proof plate 3"></a>
<a href="https://tavisrudd.github.io/rotation-and-returns/visual_proof/guide.pdf#page=5"><img src="visual_proof/pages/page-5.png" width="110" alt="Go to proof plate 4"></a>
<a href="https://tavisrudd.github.io/rotation-and-returns/visual_proof/guide.pdf#page=6"><img src="visual_proof/pages/page-6.png" width="110" alt="Go to proof plate 5"></a>
<a href="https://tavisrudd.github.io/rotation-and-returns/visual_proof/guide.pdf#page=7"><img src="visual_proof/pages/page-7.png" width="110" alt="Go to proof plate 6"></a>
<a href="https://tavisrudd.github.io/rotation-and-returns/visual_proof/guide.pdf#page=8"><img src="visual_proof/pages/page-8.png" width="110" alt="Go to proof plate 7"></a>
</p>

<details>
<summary><strong>Show or hide all 7 plates</strong></summary>

<a id="proof-plate-1" name="proof-plate-1"></a><a name="user-content-proof-plate-1"></a>[↑ Thumbnails](#user-content-proof-thumbnails)

[![Plate 1. Two rows of congruent stiffness ellipses, one with fixed axes and one with turning axes. After the same push the fixed-axis mass comes home near time 2,040, and the distance with turning axes keeps growing.](visual_proof/pages/page-2.png)](https://tavisrudd.github.io/rotation-and-returns/visual_proof/guide.pdf#page=2)

<a id="proof-plate-2" name="proof-plate-2"></a><a name="user-content-proof-plate-2"></a>[↑ Thumbnails](#user-content-proof-thumbnails)

[![Plate 2. The ellipse of positions reached by unit pushes narrows to a segment at a return and opens again with one push on the other side. Its short half-axis touches zero again and again with fixed axes.](visual_proof/pages/page-3.png)](https://tavisrudd.github.io/rotation-and-returns/visual_proof/guide.pdf#page=3)

<a id="proof-plate-3" name="proof-plate-3"></a><a name="user-content-proof-plate-3"></a>[↑ Thumbnails](#user-content-proof-thumbnails)

[![Plate 3. A weaker ellipse fits inside the earlier one after a turn of 7 degrees, touches it at two points at 14.9 degrees and sticks out at 27 degrees. A right triangle with sides 4/5 and 3/5 gives the speed limit at ratio 9:1.](visual_proof/pages/page-4.png)](https://tavisrudd.github.io/rotation-and-returns/visual_proof/guide.pdf#page=4)

<a id="proof-plate-4" name="proof-plate-4"></a><a name="user-content-proof-plate-4"></a>[↑ Thumbnails](#user-content-proof-thumbnails)

[![Plate 4. Waiting until four times the time, enlarging sixteen times and turning back reproduces every stiffness ellipse. The lower energy band at full speed touches zero at strength 27/64 and dips below it at 0.55.](visual_proof/pages/page-5.png)](https://tavisrudd.github.io/rotation-and-returns/visual_proof/guide.pdf#page=5)

<a id="proof-plate-5" name="proof-plate-5"></a><a name="user-content-proof-plate-5"></a>[↑ Thumbnails](#user-content-proof-thumbnails)

[![Plate 5. A schedule that pauses and turns back never exceeds the squared full speed. In a right triangle with one fixed side, less turning gives a shorter hypotenuse, so no schedule at a fixed ratio beats full speed.](visual_proof/pages/page-6.png)](https://tavisrudd.github.io/rotation-and-returns/visual_proof/guide.pdf#page=6)

<a id="proof-plate-6" name="proof-plate-6"></a><a name="user-content-proof-plate-6"></a>[↑ Thumbnails](#user-content-proof-thumbnails)

[![Plate 6. The best threshold over fixed stiffness ratios peaks at 27/64 for 9:1. A unit length cut into four parts has the largest product when all four are equal, which happens at that ratio.](visual_proof/pages/page-7.png)](https://tavisrudd.github.io/rotation-and-returns/visual_proof/guide.pdf#page=7)

<a id="proof-plate-7" name="proof-plate-7"></a><a name="user-content-proof-plate-7"></a>[↑ Thumbnails](#user-content-proof-thumbnails)

[![Plate 7. Bars across the negative energy regions show no returns with turning at strength 0.36, equal rates near 0.524 and 1.55 times as many with turning at 1. Direct counts for the stretched exponential show the same reversal.](visual_proof/pages/page-8.png)](https://tavisrudd.github.io/rotation-and-returns/visual_proof/guide.pdf#page=8)

</details>

## Overview

Tie a mass to a spring that is slowly wearing out, and give it a push. Will it come back?

Now make the spring stiff in one direction and soft in the other. As it wears out, slowly turn those two directions, without changing either stiffness. Take stiffnesses 0.42/t² and 0.42/(9t²), and push the mass away from home at time t = 1. If the directions stay fixed, a push along the stiff one brings the mass home at t ≈ 2,040, and then again and again. If they turn through the angle ¾ log t, the mass never comes home, whichever way it was pushed. At every instant the two springs have exactly the same pair of stiffnesses.

There is an exact limit to how much turning can help. If the stiffnesses are g/t² and κg/t², fixed axes prevent returns only up to g = 1/4. If the spring must weaken in every direction, turning can raise this to g = 27/64, and no further.

## What we do not claim

Our theorems concern planar systems with a fixed ratio, and they count conjugate returns, which is different from repeated crossings by one generic launch. The numerical illustrations use floating-point arithmetic and are not certified enclosures. For varying ratios we have only numerical evidence.

## Companion note

[A Poisson Clock for a Linear Oscillator](https://tavisrudd.github.io/rotation-and-returns/companion/poisson-clock.pdf) is separate from the paper. It gives an exact random stick-breaking identity for the same kind of equation.

## Build

`make check` rebuilds both PDFs in the Nix shell of `toolchain/flake.nix` and compares them with the tracked copies. `make update` replaces them. `make verify` repeats the checks described in [verification/README.md](verification/README.md).

## AI assistance

This project was developed with extensive assistance from OpenAI Codex and
Anthropic Claude. Under the author's direction, the systems assisted with
proof exploration, literature research, exact computation, verification,
and manuscript drafting and revision. The author checked the resulting
arguments, computations, code, and cited sources, reviewed and edited all
AI-assisted material, and assumes responsibility for all content.

## Citation

Tavis Rudd, *Rotation and Returns in an Aging Spring: The Sharp 27/64 Threshold and a Reversal above It*, 2026. [doi:10.5281/zenodo.25677197](https://doi.org/10.5281/zenodo.25677197)

## License

Creative Commons Attribution 4.0 International. [License text](LICENSE)
