# Heilbronn discovery lab

**[Play the interactive explorer](https://nerd-neh007.github.io/heilbronn-discovery-lab/)**: the ideas and the proved results, no mathematics needed.

Papers, data and verification code on Heilbronn's triangle problem and its relatives: place n points in a region so
that the smallest triangle they span is as large as possible. The question is studied here in the square, the
triangle, the disk, arbitrary convex regions and higher dimensions, and for Parseval frames, where the triangle areas
become the minors of a matrix with orthonormal rows. Author of all papers: Ethan Hendren.

Each result below is labeled proved, or proved with computer assistance. For most of the computer-assisted proofs the
certificates and a checker that replays them in exact arithmetic are published too; the table below says where.

## Highlights

- **Triangle, n = 8, 9 and 10: exact values, proved (computer-assisted).** 2θ = 0.0677892132…, 43/784 and
  δ₁₀ = 0.0433767406…, each attained only by the known configuration, up to symmetry. Every split and closure of the
  certificate traces is replayed by a separate exact checker (92,003,233 closures for n = 10); at n = 8 the trace
  proves the value, and the equality case rests on a separate branch and bound. The traces for n = 8 and 9 were
  replayed independently by N. Sudermann-Merx. Papers: [10.5281/zenodo.24703908](https://doi.org/10.5281/zenodo.24703908), [10.5281/zenodo.24563442](https://doi.org/10.5281/zenodo.24563442), [10.5281/zenodo.24705730](https://doi.org/10.5281/zenodo.24705730).
- **Disk, n = 8, 9 and 10: exact values, proved (computer-assisted).** ½ sin(π/7), ≈ 0.17376375250860272 and
  2 sin²(π/9) sin(2π/9), with their equality cases. The proofs for n = 8 and 9 use T. Stead's Lean-verified bound for
  eight points in a convex region. Papers: [10.5281/zenodo.24616992](https://doi.org/10.5281/zenodo.24616992), [10.5281/zenodo.24697754](https://doi.org/10.5281/zenodo.24697754), [10.5281/zenodo.24865651](https://doi.org/10.5281/zenodo.24865651).
- **Any convex region, n = 9, 10, 11 and 13: the smallest triangle as a share of the points' own hull, proved
  (computer-assisted).** For eleven points the value is 2/47; each maximizer is unique up to affine maps. Papers:
  [10.5281/zenodo.24868606](https://doi.org/10.5281/zenodo.24868606), [10.5281/zenodo.25544889](https://doi.org/10.5281/zenodo.25544889), [10.5281/zenodo.24883591](https://doi.org/10.5281/zenodo.24883591), [10.5281/zenodo.25130969](https://doi.org/10.5281/zenodo.25130969).
- **Three points at the corners of a triangle: V_9 to V_13, proved (computer-assisted).** Paper: [10.5281/zenodo.25291230](https://doi.org/10.5281/zenodo.25291230).
- **Higher dimensions, proved (the tetrahedra in part with computer assistance).** For n = d + 3 points in dimension d (n odd, n ≥ 5) the smallest simplex is at most
  4 sin²(π/n)/n of the hull volume, with the equality case ([10.5281/zenodo.25382173](https://doi.org/10.5281/zenodo.25382173)); exact values for small tetrahedra in
  space and in a tetrahedron ([10.5281/zenodo.24703842](https://doi.org/10.5281/zenodo.24703842), [10.5281/zenodo.25367992](https://doi.org/10.5281/zenodo.25367992)).
- **Parseval frames, proved (computer-assisted).** Seven vectors in complex dimension three: the largest least squared
  3 × 3 minor is 1/49, attained only by a Fourier frame, up to a left unitary, column phases and permutations
  ([10.5281/zenodo.25218895](https://doi.org/10.5281/zenodo.25218895); verification package [10.5281/zenodo.25253180](https://doi.org/10.5281/zenodo.25253180)). Two-row complex frames with seven columns: 1/(25 + 2√5)
  ([10.5281/zenodo.25292603](https://doi.org/10.5281/zenodo.25292603)).
- **One problem behind them (proved).** The least minor of an optimal Parseval frame with r rows and Heilbronn's
  simplex problem in dimension r − 1 have matching decay exponents: r + 2β for frames when β is the exponent for
  simplices, for the lower and the upper exponent separately; neither exponent is computed ([10.5281/zenodo.25546537](https://doi.org/10.5281/zenodo.25546537)).
  Heilbronn's triangle problem normalized by the points' own scatter, erasure-robust Parseval frames, Gale diagrams
  and canonical multigrid tilings are slices or dual readings of one extremal problem on the Grassmannian
  ([10.5281/zenodo.25512716](https://doi.org/10.5281/zenodo.25512716)). A balance law holds at its optima: at every local maximizer the orthogonal projection is a convex
  combination of the oblique projections attached to the tied minors ([10.5281/zenodo.25551669](https://doi.org/10.5281/zenodo.25551669)).
- **Frames: which one best survives the worst loss?** A Parseval frame spreads a signal over n vectors; its least minor
  measures the worst case when all but r of them are lost. The same balance condition holds for flags and spinors, where
  exact values are proved ([10.5281/zenodo.25578286](https://doi.org/10.5281/zenodo.25578286)). For real frames with three rows, one weighted product
  of the tied minors certifies the best frame of every cell up to eight columns, and fails in an explicit cell at nine
  (computer-assisted, [10.5281/zenodo.25582327](https://doi.org/10.5281/zenodo.25582327)). An invitation to the subject, with fifteen open problems:
  *Max–min Plücker coordinates* ([10.5281/zenodo.25571137](https://doi.org/10.5281/zenodo.25571137)).
- **FramesLean: the frames results, machine-checked in Lean 4 with Mathlib.** Version 1.8.0 ([10.5281/zenodo.25619100](https://doi.org/10.5281/zenodo.25619100);
  https://github.com/NERD-NEH007/FramesLean) adds nine folders. Among the results checked so far: the value 1/24 for six
  vectors in complex dimension three, the balance law, the bounds 2/n³ and 16(n − 1)/n⁴ for complex two-row frames with
  n columns, and the values 1/16 and 1/9 for the real and complex full flags in dimension three. The library's README states
  what each folder proves and which results are conditional. For Heilbronn-type problems: HeilbronnLean v1.2.0 ([10.5281/zenodo.25315068](https://doi.org/10.5281/zenodo.25315068);
  https://github.com/NERD-NEH007/HeilbronnLean).
- **Square, n = 9, proved (computer-assisted).** H(9) = (9√65 − 55)/320: an independent second proof ([10.5281/zenodo.24703811](https://doi.org/10.5281/zenodo.24703811)); the first exact proof is
  Orden's (10 November 2026).

**Interactive explorers** (proved and published results only): [the explorer](https://nerd-neh007.github.io/heilbronn-discovery-lab/), a tour for everyone; [the Heilbronn Atlas](https://nerd-neh007.github.io/heilbronn-discovery-lab/atlas/), with a sandbox and a map of each proof, data checked against pinned fingerprints; [papers and data files](https://nerd-neh007.github.io/heilbronn-discovery-lab/results.html)

## Recent

- 2026-12-24: FramesLean v1.8.0 ([10.5281/zenodo.25619100](https://doi.org/10.5281/zenodo.25619100)): nine folders added, on Lean 4.33.1.
- 2026-12-23: *Max–min Plücker coordinates* ([10.5281/zenodo.25571137](https://doi.org/10.5281/zenodo.25571137)); *Balance laws for max–min
  problems on orbits: two classes, flags and spinors* ([10.5281/zenodo.25578286](https://doi.org/10.5281/zenodo.25578286)); *The three-row law:
  true through eight columns, false at nine* ([10.5281/zenodo.25582327](https://doi.org/10.5281/zenodo.25582327)).
- 2026-12-23: *A balance law for max–min minors of Parseval frames* ([10.5281/zenodo.25551669](https://doi.org/10.5281/zenodo.25551669)) and FramesLean v1.7.0
  ([10.5281/zenodo.25551615](https://doi.org/10.5281/zenodo.25551615)).
- 2026-12-22: *One extremal problem behind Heilbronn triangles, Parseval frames, Gale diagrams and multigrid
  tilings* ([10.5281/zenodo.25512716](https://doi.org/10.5281/zenodo.25512716)); *Heilbronn's triangle problem in the complex plane C² and the least minor of complex
  frames* ([10.5281/zenodo.25545046](https://doi.org/10.5281/zenodo.25545046)); *Balls resting on a table and the least minor of two-row complex Parseval frames*
  ([10.5281/zenodo.25545733](https://doi.org/10.5281/zenodo.25545733)); *Worst-case erasures and the strip problem* ([10.5281/zenodo.25545200](https://doi.org/10.5281/zenodo.25545200)); *An explicit saddle point for the
  likelihood function of the squared Grassmannian* ([10.5281/zenodo.25544533](https://doi.org/10.5281/zenodo.25544533)); *The least squared-area share of six, seven and
  eight planar points* ([10.5281/zenodo.25512390](https://doi.org/10.5281/zenodo.25512390)); version 1.1 of the ten-point convex-hull paper ([10.5281/zenodo.25544889](https://doi.org/10.5281/zenodo.25544889)); version 1.2
  of the exponent paper ([10.5281/zenodo.25546537](https://doi.org/10.5281/zenodo.25546537)).
- 2026-12-21: *Collision moments of Parseval frames* ([10.5281/zenodo.25505180](https://doi.org/10.5281/zenodo.25505180)); *Affine templates for Heilbronn's triangle
  problem* ([10.5281/zenodo.25506241](https://doi.org/10.5281/zenodo.25506241)); *Finite transfers between simplex volumes and Grassmannian minors* ([10.5281/zenodo.25506184](https://doi.org/10.5281/zenodo.25506184));
  *Frames and small triangles: a Parseval bound for the Heilbronn problem*, version 1.1 ([10.5281/zenodo.25506754](https://doi.org/10.5281/zenodo.25506754)).
- Earlier results are in the table and the list of papers below.

## Results

| problem | value | status | conditional on | paper | data |
|---|---|---|---|---|---|
| square, n = 9 | (9√65 − 55)/320 = 0.0548759991… | proved (computer-assisted), unique up to the symmetries of the square; an independent second proof (first exact proof: Orden, 10 November 2026) | — | [10.5281/zenodo.24703811](https://doi.org/10.5281/zenodo.24703811) (v2) | this repository, release v1.0-n9 |
| triangle, n = 8 | 2θ = 0.0677892132…, θ the real root of the Chen–Zeng–Zhou septic | proved (computer-assisted), unique up to affine maps; the certificate trace (value) was independently replayed (Sudermann-Merx, 19 November 2026), and the equality case rests on the branch and bound | — | [10.5281/zenodo.24703908](https://doi.org/10.5281/zenodo.24703908) (v4) | [10.5281/zenodo.24337873](https://doi.org/10.5281/zenodo.24337873) |
| triangle, n = 9 | 43/784 | proved (computer-assisted), unique up to affine maps; trace independently replayed (Sudermann-Merx, 19 November 2026) | — | [10.5281/zenodo.24563442](https://doi.org/10.5281/zenodo.24563442) (v3, erratum) | [10.5281/zenodo.24331022](https://doi.org/10.5281/zenodo.24331022) |
| triangle, n = 10 | δ₁₀ = 0.0433767406780570017601… | proved (computer-assisted), unique up to affine maps (Cantrell's configuration, June 2007); independent replays welcome | — | [10.5281/zenodo.24705730](https://doi.org/10.5281/zenodo.24705730) (v1.1) | [10.5281/zenodo.24426026](https://doi.org/10.5281/zenodo.24426026) |
| triangle with three points at its corners, m = 9 points | V_9 = 0.0478525514… of the triangle's area | proved (computer-assisted), attained by a configuration with threefold rotational symmetry and fifteen smallest triangles; V_4 to V_8 are in the same paper | — | [10.5281/zenodo.24868196](https://doi.org/10.5281/zenodo.24868196) | verification package and replay receipt: [10.5281/zenodo.24875190](https://doi.org/10.5281/zenodo.24875190) |
| triangle with three points at its corners, m = 10 to 13 points | V_10 = 0.0371124…, V_11 = 0.0307652…, V_12 = 0.0270559…, V_13 = 0.0232494… of the triangle's area; also V_14 < 0.02324944889324 | proved (computer-assisted), each attained by a single configuration up to the symmetries of the triangle | — | [10.5281/zenodo.25291230](https://doi.org/10.5281/zenodo.25291230) | [10.5281/zenodo.25291942](https://doi.org/10.5281/zenodo.25291942) |
| disk, n = 8 | ½ sin(π/7) ≈ 0.216942 (unit radius) | proved (computer-assisted), equality only for the regular heptagon plus its center | T. Stead's Lean-verified F₈ < 80001/10⁶ (rebuilt and axiom-audited) | [10.5281/zenodo.24616992](https://doi.org/10.5281/zenodo.24616992) (v2) | [10.5281/zenodo.24618238](https://doi.org/10.5281/zenodo.24618238) (v2) |
| disk, n = 9 | ≈ 0.17376375250860272 (unit radius) | proved (computer-assisted), unique up to rotation and reflection; the production receipt is matched obligation by obligation by an independent checker, and the released package replays it | T. Stead's Lean-verified F₈ (rebuilt and axiom-audited); the anchored constants of paper 11 | [10.5281/zenodo.24697754](https://doi.org/10.5281/zenodo.24697754) (v3) | [10.5281/zenodo.24628173](https://doi.org/10.5281/zenodo.24628173) |
| disk, n = 10 | 2 sin²(π/9) sin(2π/9) ≈ 0.1503837 (unit radius) | proved (computer-assisted), equality exactly for the regular inscribed nonagon with the tenth point in a small central region (Cantrell's configuration); hulls 6–8 by three exact sign-pattern certificates, each matched by an independent enumeration | — | [10.5281/zenodo.24865651](https://doi.org/10.5281/zenodo.24865651) | in the paper record |
| any convex region, n = 9 | smallest triangle < 13/200 of the points' own hull area | proved (computer-assisted); upper bound, superseded by the exact value in the next row (paper 22) | T. Stead's Lean-verified F₈; the anchored constants of paper 11 | [10.5281/zenodo.24705793](https://doi.org/10.5281/zenodo.24705793) (v3.1) | in the paper record |
| any convex region, n = 9 | smallest triangle / own hull area = α = 0.0640647523…, a root of an explicit irreducible polynomial of degree 14 | proved (computer-assisted), unique up to affine maps (Cantrell's configuration, 2007); value and polynomial were known as records, the proof of optimality is new | — | [10.5281/zenodo.24868606](https://doi.org/10.5281/zenodo.24868606) | proof package and replay receipt: [10.5281/zenodo.24868546](https://doi.org/10.5281/zenodo.24868546) |
| any convex region, n = 10 | smallest triangle / own hull area = ρ = 0.0519930715…, root of 9088ρ⁴ − 4928ρ³ + 708ρ² − 44ρ + 1 | proved (computer-assisted), unique up to affine maps (Cantrell's configuration, 2007); value and polynomial were known as records, the proof of optimality is new | — | [10.5281/zenodo.25544889](https://doi.org/10.5281/zenodo.25544889) (v1.1; v1.0: [10.5281/zenodo.24867190](https://doi.org/10.5281/zenodo.24867190)) | in the paper record |
| any convex region, n = 11 | smallest triangle / own hull area = 2/47 = 0.0425531914… | proved (computer-assisted), unique up to affine maps (Cantrell's configuration, 2007: octagon with three interior points, 28 smallest triangles); the configuration was known as a record, the proof of optimality is new | — | [10.5281/zenodo.24883591](https://doi.org/10.5281/zenodo.24883591) | proof package and replay receipt: [10.5281/zenodo.24883557](https://doi.org/10.5281/zenodo.24883557) |
| any convex region, n = 13 | smallest triangle / own hull area = 0.0309372079216208…, specified exactly by an isolated solution of a polynomial system | proved (computer-assisted), unique up to affine maps and relabeling (ten hull vertices, three interior points, nineteen smallest triangles) | — | [10.5281/zenodo.25130969](https://doi.org/10.5281/zenodo.25130969) | — |
| three dimensions, n = 6 | smallest tetrahedron / own hull volume = 2/√3 − 1 | proved, unique up to affine maps (octahedral hull); n = 7 and 8 determined in the same paper (computer-assisted) | — | [10.5281/zenodo.24703842](https://doi.org/10.5281/zenodo.24703842) (v3) | in the paper record |
| tetrahedron, n = 6, 7, 8 | smallest tetrahedron / volume of the tetrahedron = 14/135, 7/108 and 37/864 | proved; the optima for six and seven points are unique up to relabeling and the symmetries of the tetrahedron | — | [10.5281/zenodo.25367992](https://doi.org/10.5281/zenodo.25367992) | [10.5281/zenodo.25314366](https://doi.org/10.5281/zenodo.25314366); n = 8: [10.5281/zenodo.25367996](https://doi.org/10.5281/zenodo.25367996) |
| three dimensions, n = 9 | smallest tetrahedron / own hull volume = u ≈ 0.03717443712137322873, an algebraic number | determined in the paper; attained by a unique nine-vertex configuration with sixteen tied tetrahedra | — | [10.5281/zenodo.25367992](https://doi.org/10.5281/zenodo.25367992) | [10.5281/zenodo.25314366](https://doi.org/10.5281/zenodo.25314366) |
| dimension d, n = d + 3 points, n odd, n ≥ 5 | smallest d-simplex / hull volume = 4 sin²(π/n)/n | proved; attained only by the configuration whose Gale diagram is a regular n-gon, up to affine maps | — | [10.5281/zenodo.25382173](https://doi.org/10.5281/zenodo.25382173) | [10.5281/zenodo.25382162](https://doi.org/10.5281/zenodo.25382162) |
| complex Parseval frames, two rows, n = 7 columns | largest least squared 2×2 minor = 1/(25+2√5) | proved (computer-assisted), attained only by a weighted pentagonal bipyramid; the paper also determines n ≤ 6, n = 9 and n = 12 | — | [10.5281/zenodo.25292603](https://doi.org/10.5281/zenodo.25292603) | — |
| complex Parseval frames, seven vectors in dimension three | largest least squared 3×3 minor = 1/49 | proved (computer-assisted); equality only for the Fourier frame with frequencies 1, 2 and 4 modulo seven, up to a left unitary, column phases and permutations | — | [10.5281/zenodo.25125525](https://doi.org/10.5281/zenodo.25125525) | — |

Values in the triangle are the minimum area divided by the area of the triangle. Priority digests (hash commitments
deposited before the full releases): triangle n = 10, [10.5281/zenodo.24447262](https://doi.org/10.5281/zenodo.24447262);
disk n = 8, [10.5281/zenodo.24570480](https://doi.org/10.5281/zenodo.24570480); disk n = 9, [10.5281/zenodo.24618958](https://doi.org/10.5281/zenodo.24618958).

## Papers

The PDFs in `papers/` are the versions first released here. The current version of each paper is the one on Zenodo.

1. **A computer-assisted proof that the known nine-point Heilbronn configuration in the unit square is optimal.**
   (`papers/heilbronn_n9.pdf`; code `code/exp110/`, run logs `certificates/exp110/`.)
   Zenodo: https://doi.org/10.5281/zenodo.24703811 (paper, version 2; v1.1, which credits Orden:
   https://doi.org/10.5281/zenodo.24440646; v1.0:
   https://doi.org/10.5281/zenodo.24234317)
   Result: H(9) = (9√65 − 55)/320, attained only by the known configuration up to the symmetries of the square.
   An exact computer-assisted proof by Orden (https://doi.org/10.5281/zenodo.24094373, 10 November 2026) predates
   ours; ours is an independent second proof, with a different reduction, search, local certificate and code.
   **The code was written with AI assistance (Claude, Anthropic). No one outside has re-run our branch and bound
   yet. Independent verification is welcome.**
2. **A computer-assisted proof of optimality for Heilbronn's problem with eight points in a triangle.**
   (`papers/heilbronn_tri8.pdf`; code `code/exp113/`, run logs `certificates/exp113/`;
   trace checker `code/trace-tri8/`; release v1.4-tri8.)
   Zenodo: https://doi.org/10.5281/zenodo.24703908 (paper, version 4: value and maximizers proved, computer-assisted;
   v3 erratum: https://doi.org/10.5281/zenodo.24520863; v2: https://doi.org/10.5281/zenodo.24338251)
   Certificate trace and checker: https://doi.org/10.5281/zenodo.24337873 (dataset)
   Result: in the triangle {x, y ≥ 0, x + y ≤ 1}, 8 points have a triangle of area at most θ, the unique real
   root of the septic conjectured by Chen, Zeng and Zhou (normalized value 2θ ≈ 0.0677892). The value is attained
   only by the known configuration, up to the 6 symmetries.
   **Two proofs.** The first is an exact branch and bound; it proves the value and the equality case. The second,
   independent proof of the value uses the cell-graph method of paper 3 and comes with a **replayable certificate
   trace**: 2,950 shards and 4,379,630 closures, replayed in exact arithmetic by a separate checker that does not
   use the search code. That checker also re-checks the local certificate (Newton–Kantorovich existence, and the
   first-order basin). The v3 erratum makes this split explicit: the trace proves the value, and the equality case
   rests on the branch and bound. The proof is AI-assisted. The trace was replayed independently by
   N. Sudermann-Merx on 19 November 2026, and his receipt matches ours. See `code/trace-tri8/README.md`.
3. **A computer-assisted proof of optimality for Heilbronn's problem with nine points in a triangle.**
   (`papers/heilbronn_tri9.pdf`; code `code/exp127/`, `code/exp136/`; run logs `certificates/exp127/`;
   trace checker `code/trace-tri9/`; release v1.3-tri9.)
   Zenodo: https://doi.org/10.5281/zenodo.24563442 (paper, v3 erratum: both cover radii; v2:
   https://doi.org/10.5281/zenodo.24331376)
   Certificate trace and checker: https://doi.org/10.5281/zenodo.24331022 (dataset)
   Result: 9 points in a triangle have a triangle of area at most 43/784 of the container's area. The value is
   attained only by the known rational configuration, up to the 6 symmetries. Method: minimum-enclosing-triangle
   normalization to 8 contact families, cell graph and exact local certificates (after Panorias's square n = 10
   preprint).
   **Replayable certificate trace:** every split and closure of the exact search, 3,854 shards and 69,194,387
   closures, is replayed in exact arithmetic by a separate checker that does not use the search code. The strict
   eight-family release receipt is complete. The proof is AI-assisted. The trace was replayed independently by
   N. Sudermann-Merx on 19 November 2026, and his receipt matches ours. See `code/trace-tri9/README.md`.
4. **A computer-assisted proof of optimality for Heilbronn's problem with ten points in a triangle.**
   (`papers/heilbronn_tri10.pdf`; trace checker `code/trace-tri10/`; release v1.5-tri10.)
   Zenodo: https://doi.org/10.5281/zenodo.24705730 (paper, version 1.1 with an interactive explorer for n = 8, 9, 10;
   version 1: https://doi.org/10.5281/zenodo.24426068)
   Certificate trace and checker: https://doi.org/10.5281/zenodo.24426026 (dataset, 2.6 GB)
   Priority digest: https://doi.org/10.5281/zenodo.24447262
   Result: for ten points in a triangle, the largest possible minimum triangle area divided by the container area is
   δ₁₀ = 0.0433767406780570017601…, attained only by David Cantrell's configuration (June 2007), up to the
   6 symmetries and relabeling.
   **Replayable certificate trace:** every split and closure of the exact search, 16,166 shards and 92,003,233
   closures, is replayed in exact arithmetic by a separate checker that does not use the search code; an exact
   second-order certificate closes the neighborhood of the optimum (2,285 cover closures). The strict
   eight-family release receipt is complete. The proof is AI-assisted, and independent re-runs of the replay are
   welcome. See `code/trace-tri10/README.md`.
5. **Eight points in a disk: the Heilbronn value ½ sin(π/7).**
   Zenodo: https://doi.org/10.5281/zenodo.24616992 (paper, v2; v1: https://doi.org/10.5281/zenodo.24572451)
   (`papers/disk8_v2.pdf`). v2: the F₈ input is T. Stead's Lean-verified bound, rebuilt and axiom-audited by the
   author; the second sector program was replayed on an independent machine with matching receipts. Claims unchanged.
   Data (certificate, checker and enumeration programs): https://doi.org/10.5281/zenodo.24618238 (v2; v1:
   https://doi.org/10.5281/zenodo.24572455)
   Priority digest: https://doi.org/10.5281/zenodo.24570480
   Result: for eight points in the unit disk the smallest triangle has area at most ½ sin(π/7) = 0.216941…, with
   equality only for the regular heptagon plus its center. Proved, using T. Stead's Lean-verified F₈ < 80001/10⁶
   (rebuilt and axiom-audited by the author). The data are on Zenodo, not in this repository.
6. The structure of best-known Heilbronn configurations in the unit square: certificates, geometric families and a
   crossover at n = 43. (`papers/heilbronn_structure.pdf`) Zenodo: https://doi.org/10.5281/zenodo.24703702
   (version 2; version 1: https://doi.org/10.5281/zenodo.24235666)
   The configurations for 37 ≤ n ≤ 100 were the first entries at these sizes on the record site (12–13 November
   2026); most have since been improved there. The crossover at n = 43 and the empty-center statement for n ≤ 42
   were measured on those 12–13 November records and have not been re-measured on the current ones.
7. Critical triangles in best-known Heilbronn configurations: rattlers, walls and flat directions.
   Zenodo: https://doi.org/10.5281/zenodo.24703659 (version 3; version 2: https://doi.org/10.5281/zenodo.24500509). (`papers/critical_triangles_note.pdf`)
8. **Heilbronn optima as area-constraint stress frameworks.** (`papers/stress_frameworks.pdf`, supplement `papers/stress_frameworks_supplement.pdf`)
   Zenodo: https://doi.org/10.5281/zenodo.24904634 (version 3, paper and supplement; versions 1 and 2 were SHA-256 fingerprint records: https://doi.org/10.5281/zenodo.24485369, https://doi.org/10.5281/zenodo.24497922); census certificates with a one-command replay and the replay receipt: https://doi.org/10.5281/zenodo.24904617.
   Result: at a best placement the Lagrange multipliers of the tied triangles and the boundary form a balanced web of forces, like a framework; the wall forces obey exact balance laws and are unique in a triangle. At the 248 best known records in the triangle, the square and the free container (as of 23 November 2026, KKT points to their published precision), equality in the lower bound of paper 25 holds at all 248 numerically and is certified at 177, and the tied triangles have the largest rank the count allows (certified at the same 177, numerically at the other 71). At local maximizers this can fail: an exact 13-point example. Replayed on Windows; Linux replays are invited.
9. The second variation of the smallest ear of a polygon.
   Zenodo: https://doi.org/10.5281/zenodo.24697917 (version 2, with its figure script; version 1: https://doi.org/10.5281/zenodo.24617074) (`papers/ear_second_variation.pdf`)
   Near the regular n-gon, on a slice transverse to its affine orbit, the minimum ear area divided by the polygon
   area decreases at least quadratically, with an explicit coefficient for n ≥ 6 and a closed form for n = 7; a
   quantitative refinement of the Gronchi–Longinetti inequality.
10. **Nine points in a disk: Heilbronn's problem and exact pair-marginal certificates.** (`papers/heilbronn_disk9.pdf`)
    Zenodo: https://doi.org/10.5281/zenodo.24697754 (paper, version 3, with an interactive explorer; version 1: https://doi.org/10.5281/zenodo.24628156);
    verification programs, data and receipts:
    https://doi.org/10.5281/zenodo.24628173 (dataset). Priority digest: https://doi.org/10.5281/zenodo.24618958
    Result: for nine points in the closed unit disk the largest possible minimum triangle area is
    ≈ 0.17376375250860272, attained by one configuration up to rotation and reflection (first found by D. Cantrell,
    2006). Every hull size but eight closes by hand; hull eight closes by an exact finite cover built from
    pair-marginal certificates, accepted by a production checker and matched by an independent one.
11. **Anchored Heilbronn numbers in a triangle.** Zenodo: https://doi.org/10.5281/zenodo.24868196 (paper, version 3, adds the nine-point case V_9;
    version 2: https://doi.org/10.5281/zenodo.24703778; version 1: https://doi.org/10.5281/zenodo.24619302);
    case checks, verification programs and receipts: https://doi.org/10.5281/zenodo.24875190 (dataset, version 3 with the V_9 package and replay receipt; first version https://doi.org/10.5281/zenodo.24619508). Replayed on Windows; Linux replays are invited.
    Version 4 (adds ten to thirteen points and a bound for fourteen): https://doi.org/10.5281/zenodo.25291230; case checks, verification programs and receipts, version 4: https://doi.org/10.5281/zenodo.25291942
12. **A 13/200 upper bound for the nine-point Heilbronn problem in convex regions.**
    Zenodo: https://doi.org/10.5281/zenodo.24705793 (paper, version 3.1, with its exact replay archive, checker and the
    13/200 sandbox explorer; version 3: https://doi.org/10.5281/zenodo.24697668;
    version 1: https://doi.org/10.5281/zenodo.24657329).
    Result: for nine points with positive hull area, the smallest triangle is strictly below 13/200 of the hull area.
13. **Small tetrahedra spanned by six, seven, and eight points.** Zenodo: https://doi.org/10.5281/zenodo.24703842
    (version 3, with an interactive explorer; version 2: https://doi.org/10.5281/zenodo.24667060; version 1: https://doi.org/10.5281/zenodo.24662256). Exact own-hull values in three dimensions.
14. **Near-regular polygons in a disk: an explicit stability bound for the inscribed-polygon inequality.**
    Zenodo: https://doi.org/10.5281/zenodo.24593762
15. **Sharp area-deficit stability for polygons in the unit disk.** Zenodo: https://doi.org/10.5281/zenodo.24697872
    (version 3; version 1: https://doi.org/10.5281/zenodo.24629215)
16. **The sharp area envelope for inward vertices of disk polygons.** Zenodo: https://doi.org/10.5281/zenodo.24697814
    (version 3; version 1: https://doi.org/10.5281/zenodo.24639388)
17. **Optimal worst-minor designs for six, seven, and eight real Parseval measurements.**
    Zenodo: https://doi.org/10.5281/zenodo.24698146 (with the seven- and eight-column proof archives). Exact optimal
    worst 3×3 minors of real 3×n Parseval matrices for n = 6, 7, 8 (n = 8 takes Finschi's published catalog of
    rank-three oriented matroids as an input).
18. **Worst-pair determinants of complex Parseval frames with five, six, and seven columns.**
    Zenodo: https://doi.org/10.5281/zenodo.24698148 (companion to paper 17). Optimum 1/12 for five columns and 1/18 for
    six (the equal-weight Bloch octahedron, uniquely); for seven columns a weighted pentagonal bipyramid attains
    about 0.0339304 and the optimum is below 0.0360084.
19. **Small Heilbronn values across containers: bounds, configurations and equality.**
    Zenodo: https://doi.org/10.5281/zenodo.24704001. A comparison of small exact values in the triangle, square, disk
    and convex containers, each labeled proved, conjectured or open, with seven worked examples.

20. **Ten points in a disk: a proof of optimality for Heilbronn's problem.** (`papers/ten_points_in_a_disk.pdf`)
    Zenodo: https://doi.org/10.5281/zenodo.24865651 (paper, proof package with a one-command replay, and the replay receipt).
    Result: for ten points in the closed unit disk the smallest triangle has area at most 2 sin²(π/9) sin(2π/9), with equality
    exactly for the regular inscribed nonagon with the tenth point in a small central region (configuration first found by
    D. Cantrell, 2006–2007). Hulls 3–5, 9 and 10 close by hand; hulls 6–8 reduce to own-hull bounds, settled by exact
    certificates. Replayed on Windows and, with the unmodified one-command replay, on Linux (Ubuntu, GitHub Actions, 7 December 2026).

21. **Ten points and their convex hull: a proof of optimality for Heilbronn's problem.** (`papers/ten_points_convex_hull.pdf`)
    Zenodo: https://doi.org/10.5281/zenodo.24867190 (paper, proof package with a one-command replay, and the replay receipt).
    Result: the own-hull Heilbronn number F_10 equals ρ = 0.0519930715…, with a unique maximizer up to affine maps; along the way the
    numbers F_n^(h) by hull size are determined for n ≤ 7 and for n = 8 except h = 7, and bounded for n = 9. Replayed on Windows and, with the unmodified one-command replay, on Linux (Ubuntu, GitHub Actions, 7 December 2026).
22. **Nine points and their convex hull: a proof of optimality for Heilbronn's problem.** (`papers/nine_points_convex_hull.pdf`)
    Zenodo: https://doi.org/10.5281/zenodo.24868606 (paper); proof package with a one-command replay and the replay receipt: https://doi.org/10.5281/zenodo.24868546.
    Result: the own-hull Heilbronn number F_9 equals α = 0.0640647523…, with a unique maximizer up to affine maps; with the ten-point case, the own-hull Heilbronn numbers are known for every n ≤ 10. Replayed on Windows and, with the unmodified one-command replay, on Linux (Ubuntu, GitHub Actions, 7 December 2026).
23. **Eleven points and their convex hull: a proof of optimality for Heilbronn's problem.** (`papers/eleven_points_convex_hull.pdf`)
    Zenodo: https://doi.org/10.5281/zenodo.24883591 (paper); proof package with a one-command replay and the replay receipt: https://doi.org/10.5281/zenodo.24883557.
    Result: the own-hull Heilbronn number F_11 equals 2/47, with a unique maximizer up to affine maps (Cantrell's configuration); the sharp values for nine and ten points with five, six or seven hull vertices are also determined, including a two-dimensional family of maximizers for ten points with seven hull vertices. Replayed on Windows and, with the unmodified one-command replay, on Linux (Ubuntu, GitHub Actions, 7 December 2026).
24. **No three in line with full square symmetry: exact maxima on odd boards from 41 to 71.** (`papers/no_three_in_line_full_symmetry.pdf`)
    Zenodo: https://doi.org/10.5281/zenodo.24883750 (paper); verification package with a one-command replay and the replay receipt: https://doi.org/10.5281/zenodo.24883736.
    Result: the largest fully symmetric no-three-in-line sets on the n x n grid for every odd n from 41 to 71 and for n = 48, with their defects 2n minus the size; the exact criterion for defect two on odd sides; a linear bound below 2n for sets with small rank variation. A related problem rather than a Heilbronn result; the same method of explicit sets plus replayed exhaustive certificates. Replayed on Windows; Linux replays are invited.
25. **The smallest triangles at a Heilbronn optimum: a stress bound and a rank conjecture.** (`papers/smallest_triangles_rank_conjecture.pdf`)
    Zenodo, version 1.1 (current, the PDF here): https://doi.org/10.5281/zenodo.24948594 (paper); verification package with a one-command replay and the replay receipt: https://doi.org/10.5281/zenodo.24948523. Version 1.0: https://doi.org/10.5281/zenodo.24903709 (paper), https://doi.org/10.5281/zenodo.24903645 (package). Version 1.1 cites paper 8 by its published record, moves the case counts of Theorem 6.7 into a table, adds a paragraph on classification, and corrects open problem 4.
    Result: a lower bound for the self-stresses of a tie pattern combining closed surfaces, symmetry and counting (Theorem 3.2); Conjecture 4.1 (generic rank of the tied triangles at a global maximizer), proved in convex position, for at most five points, and at every determined global maximizer; the crossed-link and dressed-system mechanisms excluded at global maximizers with at most eight points; a check at the 248 best known records of a public table. Replayed on Windows and, with the unmodified one-command replay, on Linux (Ubuntu, GitHub Actions, 7 December 2026; versions 1.0 and 1.1).

26. **Optimal two-row complex Parseval frames and a weighted Tammes problem.**
    Zenodo: https://doi.org/10.5281/zenodo.25292603 (version 2.0; version 1.0: https://doi.org/10.5281/zenodo.25075731).
27. **Erasure-robust Parseval frames with seven vectors — The sharp determinant bound in complex dimension three.**
    Zenodo: https://doi.org/10.5281/zenodo.25125525
28. **Thirteen points and their convex hull: A sharp bound and affine uniqueness for Heilbronn's triangle problem.**
    Zenodo: https://doi.org/10.5281/zenodo.25130969
29. **Small tetrahedra in a tetrahedron, nine points in space, and seven points in four dimensions.**
    Zenodo: https://doi.org/10.5281/zenodo.25367992 (version 2.0; version 1.0: https://doi.org/10.5281/zenodo.25314368); verification data: https://doi.org/10.5281/zenodo.25314366; eight points in a tetrahedron, verification data for δ₈ = 37/864: https://doi.org/10.5281/zenodo.25367996
30. **The least minor of optimal Parseval frames and the Heilbronn exponent.**
    Zenodo: https://doi.org/10.5281/zenodo.25546537 (version 1.2; version 1.0: https://doi.org/10.5281/zenodo.25367677)
31. **Heilbronn's problem for few points in high dimension: exact values in codimension three and the triangle problem in codimension four.**
    Zenodo: https://doi.org/10.5281/zenodo.25382173; verification data: https://doi.org/10.5281/zenodo.25382162
32. **Eight complex Parseval columns and the square antiprism.**
    Zenodo: https://doi.org/10.5281/zenodo.25130776
33. **Symmetry orbits of optimal complex two-row Parseval frames.**
    Zenodo: https://doi.org/10.5281/zenodo.25132011
34. **Signed logarithmic certificates and optimal worst-minor designs for nine through twelve real Parseval measurements.**
    Zenodo: https://doi.org/10.5281/zenodo.25139023

35. **Erasure-robust Parseval frames: exact max–min minors and the optimality of unbiased bases.**
    Zenodo: https://doi.org/10.5281/zenodo.24987005
36. **A shared row and a sharper determinant bound: Eight complex Parseval measurements in dimension three.**
    Zenodo: https://doi.org/10.5281/zenodo.25221427
37. **Frames and small triangles: a Parseval bound for the Heilbronn problem.**
    Zenodo: https://doi.org/10.5281/zenodo.25506754 (version 1.1)
38. **Collision moments of Parseval frames: sharp constants, equality cases, collision entropy, and the least outcome probability.**
    Zenodo: https://doi.org/10.5281/zenodo.25505180
39. **Affine templates for Heilbronn's triangle problem: Four and five points in planar convex bodies.**
    Zenodo: https://doi.org/10.5281/zenodo.25506241
40. **Finite transfers between simplex volumes and Grassmannian minors, with first-order certificates for least tile volumes in multigrids.**
    Zenodo: https://doi.org/10.5281/zenodo.25506184
41. **The least squared-area share of six, seven and eight planar points.**
    Zenodo: https://doi.org/10.5281/zenodo.25512390 (version 1.1; version 1.0, six and seven points: https://doi.org/10.5281/zenodo.25505221)
42. **One extremal problem behind Heilbronn triangles, Parseval frames, Gale diagrams and multigrid tilings.**
    Zenodo: https://doi.org/10.5281/zenodo.25512716
43. **Heilbronn's triangle problem in the complex plane C² and the least minor of complex frames.**
    Zenodo: https://doi.org/10.5281/zenodo.25545046 (version 1.2)
44. **An explicit saddle point for the likelihood function of the squared Grassmannian.**
    Zenodo: https://doi.org/10.5281/zenodo.25544533
45. **Worst-case erasures and the strip problem.**
    Zenodo: https://doi.org/10.5281/zenodo.25545200
46. **Balls resting on a table and the least minor of two-row complex Parseval frames.**
    Zenodo: https://doi.org/10.5281/zenodo.25545733
47. **A balance law for max–min minors of Parseval frames.**
    Zenodo: https://doi.org/10.5281/zenodo.25551669
48. **Max–min Plücker coordinates.**
    Zenodo: https://doi.org/10.5281/zenodo.25571137
49. **Balance laws for max–min problems on orbits: two classes, flags and spinors.**
    Zenodo: https://doi.org/10.5281/zenodo.25578286
50. **The three-row law: true through eight columns, false at nine.**
    Zenodo: https://doi.org/10.5281/zenodo.25582327

Later versions: paper 21 (ten points and their convex hull) is at version 1.1, https://doi.org/10.5281/zenodo.25544889. Paper 25 is at version 1.4: https://doi.org/10.5281/zenodo.25250493 (paper), https://doi.org/10.5281/zenodo.25551453 (verification packages, version 1.4.1); version 1.2: https://doi.org/10.5281/zenodo.24961371 (paper), https://doi.org/10.5281/zenodo.24961344 (verification package). Paper 11's verification data is at version 4.1: https://doi.org/10.5281/zenodo.25551554. Paper 27 is at version 1.1: https://doi.org/10.5281/zenodo.25218895 (paper), https://doi.org/10.5281/zenodo.25253180 (verification package, version 1.2).

Machine-checked libraries (Lean 4 with Mathlib): HeilbronnLean v1.2.0, https://doi.org/10.5281/zenodo.25315068 (https://github.com/NERD-NEH007/HeilbronnLean); FramesLean v1.8.0, https://doi.org/10.5281/zenodo.25619100 (https://github.com/NERD-NEH007/FramesLean; version 1.7.0: https://doi.org/10.5281/zenodo.25551615; version 1.6.0: https://doi.org/10.5281/zenodo.25314307).

Further dated SHA-256 commitments (fingerprints of manuscripts whose text is to follow):
https://doi.org/10.5281/zenodo.24498064 (crossed parallel links), https://doi.org/10.5281/zenodo.24517772 (rank drops
and their selection), https://doi.org/10.5281/zenodo.24619616 (small Heilbronn values across containers, now paper 19),
https://doi.org/10.5281/zenodo.24641267 (the 13/200 bound, before its release).

In the tables below, P1 and P2 are papers 6 and 7 of this list (the structure paper and the critical-triangles note)
and P3 is the n = 9 proof. The triangle proof (exp 113) is checked by `code/smoke_test.py` (run accounting and the exact septic identification).

Quick check (about 10 seconds; must print `ALL PASSED`):

```
pip install -r requirements.txt
python code/smoke_test.py
```

Python 3.11 or later. Tested with Python 3.15 and the versions pinned in `requirements.txt` on Windows. Run every
script from the repository root. Scripts write to `output/`, which git ignores.

## Contents

| path | what it is | papers |
|---|---|---|
| `configurations/best/n{37..100}.json` | our best configurations. Each file holds the coordinates as exact decimal expansions of the stored IEEE doubles, the stored value, the exact minimum area as a fraction `p/q` (with 40 decimals), n²t and tie counts (exactly equal, within 1e-9 and within 1e-6, relative) | P1 §4 (value tables 37–64, 65–100), P2 App. A |
| `configurations/n97_polished.json` | n = 97 re-polished (experiment 108). Its value is above the stored best, but it is **not certified**: it is a KKT point with d = 2 | P1 §4, App. C |
| `configurations/polished/n{37..100}.json` | experiment 44 polished centers, as exact rationals about 1e-31 from the certified exact local maximum. `points_30` holds these truncated toward zero to 30 decimals, with the exact minimum area of the truncated coordinates | P1 §2.3, Data availability |
| `configurations/record_values.json` | published record values for 19 ≤ n ≤ 36: the exact minimum of the published coordinates. Values only | P1 App. A, App. C |
| `configurations/records_printed/` | only what the papers print about records: the n = 22 coordinates (P2 Appendix "Coordinates") and the rattler nudges of records 21, 35 and 36 (moved points only) | P2 §4, §5, App. B |
| `configurations/small_n/optima_small.json` | n = 5–18, rebuilt by our own search without the site's coordinates | P1 §7.1, P2 §7.1 |
| `certificates/exp44/` | certificate runs of experiment 44 (`certs*.jsonl`, one line per size and run). `certs_report.jsonl` is the full run on the current library. `certs97_exp108.jsonl` is the failed n = 97 attempt | P1 §2.3, App. C |
| `certificates/exp78/` | the independent full-KKT check of experiment 78: first run, re-check of 2026-11-12, current bests (`kkt78_current.jsonl`), polished centers at the second-order sizes (`kkt78_polished.jsonl`), n = 97, the comparison with exp 44, the conjecture linter and the nudge LP | P1 §2.3, P2 §4–6 |
| `certificates/exp103/` | branch-and-bound re-proofs for n = 7 and 8: local certificates, run statistics and progress logs, the n = 9 probe | P1 §7.2 |
| `certificates/exp104/exact_forms.json` | exact values: minimal polynomials, closed forms, Galois data, and t to 300 digits. Coordinates are omitted for n ≥ 19 (published records) | P1 §7.3 (table of exact values) |
| `certificates/appendix_data.json` | the critical-triangle counts behind paper 2. Record coordinates are omitted; ours (n ≥ 39) are included | P2 §5 (records table), App. A |
| `certificates/exp109/loo.json` | leave-one-family-out control for the n = 43 break | P1 §6.2 |
| `papers/` | the papers (PDF, with LaTeX source for the earlier ones; `figures/` and `repro_table.tex` are inputs of the structure paper); `disk8_v2.pdf` and `ear_second_variation.pdf` are the published Zenodo versions | P1, P2, P3 |
| `certificates/exp110/` | the n = 9 run (`results/run_n9/`: `stats.json`, `progress.log`, `fails.jsonl` = empty, i.e. zero unprunable boxes), the n = 8 run, size probes and validation runs, and `EXP110_NOTES.md` | P3 |
| `certificates/exp112/` | rattler-repair runs (`repair.py`, `exact_check.py`). n = 39, 40, 40_global, 81 in full. For records 21, 22, 29, 35, 36 only summary fields and the moved points (record coordinates are not redistributed). `EXP112_NOTES.md` | P2 §4 |
| `code/` | verification scripts (see below) | |
| `records/` | empty. Put record files you download from the record site here (see `records/README.md`) | |

## Code

| script | what it does |
|---|---|
| `code/smoke_test.py` | quick end-to-end check (exact areas, one exp 44 and one exp 78 check, exact form n = 20, record 22 count, n = 9 closed form, exp 110 import) |
| `code/exact_min_area.py` | exact (integer and rational) minimum area and tie counts. Re-checks every `configurations/best` file, or any file given with `--file` |
| `code/verify_record_file.py` | verifies a record file **you downloaded yourself** from the record site: exact minimum, tie counts, and agreement with the value used in the papers |
| `code/exp44/certify_interval.py` | the certificate of P1 §2.3 (experiment 44): reduced tie system, radii-polynomial (Krawczyk-type) existence test, exact post-checks, first- and second-order modes. `python code/exp44/certify_interval.py --sizes 37-64` |
| `code/exp78/kkt_check.py` | the independent check (experiment 78): full KKT system and an exact Newton–Kantorovich test. `--sizes 37,40,61` |
| `code/exp78/kkt78_polished.py` | exp 78 on the exp 44 polished centers (second-order sizes 65, 76, 81, 89, 100) |
| `code/exp78/appendix.py`, `nudge.py`, `lint_conjecture.py` | critical-triangle counts, rattler nudges (LP), and the 2n−7 linter (P2) |
| `code/exp103/bb.py`, `run_par.py`, `probe.py`, `get_certs.py`, `test_sound.py` | global branch and bound for n = 7, 8 (P1 §7.2). Example: `python code/exp103/run_par.py 7 exact --workers 4 --tag n7`. This takes about 73 minutes on one core; n = 8 takes several hours |
| `code/exp104/exact_core.py`, `run.py` | exact values: high-precision Newton, LLL, exact check in Q[x]/(p), Krawczyk. Example: `python code/exp104/run.py --sizes 5` |
| `code/check_exact_forms.py` | checks that every stored minimal polynomial vanishes at the stored 300-digit value |
| `code/make_repro_table.py` | regenerates the reproducibility table of P1 Appendix C (`output/repro_table.tex`, identical to the paper's) |
| `code/make_paper_figures.py` | regenerates the four figures of P1 (`output/figures/`) from `code/figure_data/` |
| `code/exp110/` | faster branch and bound `bb2.py`, driver `run_par2.py`, probes, soundness tests, and `check_closed_form.py` (closed form of H(9)). Run commands in `code/exp110/README.md`: n = 7 about 10 min, n = 8 about 9 min, n = 9 about 16 h on 14 workers | P3 |
| `code/exp112/repair.py`, `exact_check.py` | rattler repair: single-point moves that keep t and add critical triangles, with an exact check. Writes to `output/exp112/` | P2 §4 |
| `code/hlib.py` | shared loaders and exact arithmetic |

Records 19–36 are used by several scripts: exp 44 and 78 at n ≤ 36, `appendix.py`, and `lint_conjecture.py` from
n = 20. They need the published coordinates in `records/`. Without them, those scripts skip n ≤ 36 or tell you which
file is missing. The figure script uses precomputed scalar observables (`code/figure_data/observables_records.json`)
when the records are absent, and recomputes them when the records are present. Both ways give identical output.

## What is rigorous and what is floating point

From paper 1, §2.3:

> In experiment 44, floating point only selects the active (loaded) sets, the symmetry group, the stress vertex and
> the preconditioners R. Existence and uniqueness of the exact zero (the Krawczyk test), the exact ties, the bound that
> every other triangle exceeds t on the ball, the positivity of the multipliers and the basin radius are computed in
> exact rational or interval arithmetic; in second-order mode so are the Krawczyk test of the KKT system, λ > 0,
> μ > 0 and the margin in the second-order sufficient condition. One step is not of this kind: at the symmetric
> second-order sizes 22 and 24 (both records) the KKT system is certified in the symmetry-reduced variables, and the
> lift of the reduced KKT point to a KKT point of the full system is a hand argument (invariance of the full Lagrangian
> gradient under the symmetry group), checked numerically (residual ≤ 2·10^-33). Our n = 40 is also certified in
> reduced variables (group of order 4) and rests on the same argument (full stationarity residual 2·10^-35).
> In experiment 78 every step is exact except the second-order eigenvalues, which are computed in floating point on
> an exactly computed tangent space (margins ≥ 2.4·10^-5, at n = 100) and are not interval-enclosed.
> Neither code is formally verified, and neither says anything about global optimality.

Also note:
- Every reported minimum area is recomputed in exact rational arithmetic on the stored coordinates (`exact_min_area.py`).
- Counts "within 1e-6" are relative tolerance counts. The exact count is the number within 1e-9 at the stored
  coordinates, which matches the exact ties at the certified optimum (P1 §2.1, P2 Definition "counting conventions").
- The certificates concern the polished point. The stored double-precision configuration differs from it by at most
  1e-11 at first-order sizes and by 1e-7 to 6e-6 at second-order sizes (P1 §2.3).
- Exact values (exp 104): "proved" means as defined in P1 §7.3. `check_exact_forms.py` only checks the stored
  polynomial against the stored digits.
- n = 97 is not certified (d = 2).

## Independent verification of the n = 9 proof

The value was first proved exactly, and independently, by Orden (https://doi.org/10.5281/zenodo.24094373,
10 November 2026). No one outside has re-run or reviewed our own proof yet; checks are welcome. What can be checked,
and how:

| what | how | time |
|---|---|---|
| the optimum is exactly C in Q(√65): 11 triangles of area exactly (9√65 − 55)/320, the other 73 strictly larger, C inside the certificate's existence box with the same ties | `python code/exp110/check_closed_form_exact.py` (all exact; nsimplify only proposes C) | 2 s |
| the saved run is complete and consistent: done, 0 failures, leaves − internal nodes = 36 roots, T ≤ t_lower(1 − 10⁻⁹) | `python code/exp110/verify_run.py certificates/exp110/results/run_n9 certificates/exp103/local_certs.json` | 1 s |
| P2 certificates, by an independently written checker (written from the paper's Appendix A, without the search code) | `python code/exp110/clean_room/check_p2.py certificates/exp110/p2dump/*.gz` (8 970 sampled n = 9 certificates; tests: `clean_room/test_check_p2.py`). Dump your own with `code/exp110/dump_p2.py`. In our runs it accepted all 292 120 P2 certificates of a full n = 7 run, 136 972 from n = 8 and the 8 970 from n = 9, and rejected none | 15 s |
| the search itself | re-run it: `code/exp110/README.md` (n = 7 and 8 in minutes, n = 9 about 16 h on 14 workers) | 16 h |
| the files are the ones used | `MANIFEST-n9.sha256` (`sha256sum -c MANIFEST-n9.sha256`) | 1 s |

Trusted components, and their status:
- **The search code** (`code/exp110/bb2.py`, `code/exp103/bb.py`): every discard is decided in exact integer arithmetic. The LP solver (HiGHS) only proposes multipliers. P2 has been cross-checked by the clean-room checker on samples (all of n = 7; a sample at n = 9); P0, P1 and the cover test have not been re-implemented independently. `verify_run.py` checks the run's recorded counters for consistency; it does not re-derive the boxes.
- **The local certificate** (`code/exp44/certify_interval.py`): this closes the neighborhood of the optimum. The appendices of the n = 9 paper (`papers/heilbronn_n9.pdf`) derive the P2 certificate and the basin radius; an external review of that derivation is welcome.
- **Python, numpy, numba and the OS:** standard.

## Not included

- **Record coordinates 19 ≤ n ≤ 36.** These belong to the record site and its contributors and are not
  redistributed here. Download them from https://math.tejstead.com/heilbronn and check them with
  `code/verify_record_file.py`. The only exception is the n = 22 coordinates that paper 2 prints, which are included
  with attribution. For the same reason, exp 44 polished centers for n ≤ 36 and exact record coordinates from
  exp 104 are omitted. Paper 2 says the coordinates of record 29 are in the data repository. They are the published
  coordinates, so get them from the site.
- The search engine and the exploratory experiments behind the configurations are not included (P1 §2.2 describes them).
- Experiment 109's script depends on experiment-86 code and data that are not part of this repository. Only its
  output (`loo.json`, `loo.log`) is included.

## Attribution

- Records n ≤ 36: *The Heilbronn Problem*, record tables, exact verification and attributions, maintained by
  Tej Stead, https://math.tejstead.com/heilbronn, and the contributors credited there. The n = 22 record is due to
  N. Sudermann-Merx (October 2026).
- Exact value at n = 12: F. Comellas and J. L. A. Yebra, *New lower bounds for Heilbronn numbers*, Electron. J.
  Combin. 9 (2002), #R6.
- Exact realization at n = 14: R. Chappell, https://github.com/rhyschappell/heilbronn-n14-exact. The configuration is
  due to M. Beyleveld (2006).
- The affine wall identity (every side carries total wall force t; opposite sides have equal first moments) and the
  existence of KKT multipliers are D. Trela's: *KKT stresses, affine moments, and separator flux in the Heilbronn
  triangle problem*, arXiv:2609.25035.
- The 2n−7 conjecture and the exact values for n ≤ 10: N. Sudermann-Merx, arXiv:2603.11107.

## Use of AI tools

The author used Claude, an AI system developed by Anthropic, for computation (writing and running search,
certification and analysis code) and for drafting text. All claims were checked against the computational records;
the author takes responsibility for the content. AI systems are not authors of this work.

## Citation and license

Cite the papers above (see `CITATION.cff`). Code: MIT (`LICENSE`). Data (`configurations/`, `certificates/`,
`code/figure_data/`): CC BY 4.0 (`LICENSE-DATA`). The license covers our own data only. Record data from the record
site stays under the terms of its source.
