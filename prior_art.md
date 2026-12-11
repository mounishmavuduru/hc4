# Prior art — honest attribution ledger

Result of an adversarial novelty audit (2026-08-10) whose instruction was to
FIND prior art, not to confirm novelty. Several project "results" turned out
to be known. They are demoted here and cited properly. This file overrides
any stronger claim made elsewhere in the project.

## KNOWN — must be cited, not claimed

**Identity E (Euler contraction).** ∇eᵀadj(Hess e)∇e = (d/(d−1))·e·det Hess e
for e homogeneous of degree d ≥ 2, any n.
- S. Nagaoka, S. Yazawa, *...*, J. Algebra 577 (2021) 175–202
  (arXiv:1904.01800), Prop. 2.3 — source-verified verbatim at
  `lit/nagaoka-yazawa`; this is the attribution the companion
  (`theorem_G_paper.tex`) leads with. (Note the identity is older: Hemmer
  1995 for n = 2, and the general form is in Del Pia et al. 2014 / Fox 2017
  below, so Hemmer 1995 has priority.)
- D. J. F. Fox, *Equiaffine geometry of level sets and ruled hypersurfaces
  with equiaffine mean curvature zero*, Math. Nachr. 290 (2017) 293–320
  (arXiv:1503.09108), §3 — verbatim, with the same proof (Euler +
  H·adj(H)·H = det(H)H).
- A. Del Pia, R. Hildebrand, R. Weismantel, K. Zemmer, arXiv:1408.4711,
  Lemma 5.2 — same identity for any C² homogeneous function (more general
  than our polynomial statement); attributed further to D. Hemmer,
  *Limiting curvature near singular points of algebraic curves*,
  manuscript, July 1995 (n = 2 case).
- Also the cone-specialization of Dolgachev's (1.20) below.
Verified equivalent to our statement in `identityE_is_known.py`.

**Identity H (homogenization identity).**
det Hess_{n+1}(E)|_{x₀=1} = d(d−1)·e·det Hess_n(e) − (d−1)²·B(e).
- I. V. Dolgachev, *Classical Algebraic Geometry: A Modern View*, CUP 2012,
  §1.1.4, equations (1.20)–(1.21), pp. 17–18 — "the affine equation of the
  Hessian", general n, **with our exact proof** (row reduction by Euler's
  relation, then the mirrored column reduction). Dolgachev uses the ternary
  case explicitly on p. 20.
- The lemma ledger previously called this "derived and used here". That was
  **not defensible** and is retracted.

**Theorem D (developability).** B(e) ≡ 0 ⟺ every level hypersurface has
vanishing Gauss–Kronecker curvature.
- R. C. Reilly, *Affine geometry and the form of the equation of a
  hypersurface*, Rocky Mountain J. Math. 16 (1986) 553–565, Prop. 4.
- Fox, op. cit., §2: names exactly our invariant, U(F) = U^{ij}F_iF_j, proves
  U(F) = 𝒦·|dF|^{n+2}, and credits Reilly.
- The underlying determinant identity det[[A,b],[cᵀ,d]] = d·det A − cᵀadj(A)b
  is **Cauchy's**.
- Classical differential geometry: Spivak vol. 3 p. 204; Knoblauch 1913
  pp. 89–94; collected as eq. (4.1) of Goldman, CAGD 22 (2005) 632–658.
- Algebraic-geometry side: Dolgachev, Remark 1.1.18 + Theorem 1.1.20.

**Lemma S3 (isotropic vector for all-singular symmetric subspaces).** Known
in strictly greater generality (all n, bounded rank).
- R. Gow, arXiv:1502.05547, Theorem 1 — our statement for general n over any
  field with |K| ≥ r+1, **with our proof line for line**; attributed there to
  Fillmore–Laurie–Radjavi, *On matrix spaces with zero determinant*, Linear
  and Multilinear Algebra 18 (1985) 255–266, proof of Lemma 1.
- Equivalently the classical **Bertini theorem for a linear system of
  quadrics**; stated verbatim with the maximal-rank refinement in
  J. M. Landsberg, arXiv:math/0609507.

**Lemma S1 (2×2 symmetric of linear forms, det ≡ 0 ⟹ ℓ·uuᵀ).** The r = 1
case of Meshulam / Loewy–Radwan on symmetric matrix spaces of bounded rank
(R. Meshulam, LAA 114–115 (1989) 261–271; R. Loewy, N. Radwan, *Spaces of
symmetric matrices of bounded rank*).

**Theorem F.** Our homogenization proof was unnecessary: it is a three-line
corollary of a published classification we had not cited —
M. de Bondt, A. van den Essen, *Singular Hessians*, J. Algebra 282 (2004)
195–204, Theorem 3.3 (n = 3, det Hess h = 0 ⟹ h is linearly equivalent to
a₁(x₁,x₂) + λx₃ or to a₁(x₁) + a₂(x₁)x₂ + a₃(x₁)x₃).

## FOLKLORE / ELEMENTARY — state, don't claim

- **Theorem C** (doubling structure, det Hess = (Jac(b,e))²): the block
  determinant is elementary; the doubling and its Jacobian relation are
  Meng, Appl. Math. Lett. 19 (2006) 503–510, Prop. 1.4, and Meng–Yang
  arXiv:2607.22198 Prop. 2.3. Our contribution is only the observation that
  the class is *exactly* this shape and the resulting JC₂ equivalence.
- **T0, T1** (nondegenerate quadratic part; leading form has vanishing
  Hessian determinant): implicit in Meng–Yang §2 and in de Bondt
  arXiv:1203.6605, proof of Thm 1.1(i).
- **T3** and the branch graded identities: no prior statement located, but
  the method (weight/leading-part bookkeeping on det Hess) is de Bondt's.
- **T4** (midpoint identity): the gradient case of Oda's proof of Wang's
  theorem, as printed in BCW Bull. AMS 7 (1982) p. 298.

## UNDETERMINED — no prior art located

- **Theorem G** (B(e) ≡ 0 ⟹ det Hess e ≡ 0, any n). Reilly and Fox supply
  the framework and the identity B = det Hess e · ⟨∇e, (Hess e)⁻¹∇e⟩, but
  **both work under the standing hypothesis that this quantity does not
  vanish** — Fox's paper is about affine spheres and assumes U(F) ≠ 0 and
  H(F) ≠ 0 throughout. The content of Theorem G is precisely that the
  complementary case ⟨∇e,(Hess e)⁻¹∇e⟩ ≡ 0 with det Hess e ≢ 0 is
  impossible over C for polynomials. Over R with definite Hessian this is
  vacuous, which may be why it is not in the affine-geometry literature.
  Status: no prior art found; needs expert review before being claimed.
- **The pivot dichotomy** (HC₄-with-a-pivot ⟺ JC₂) and **Theorem A**'s
  σ = 0 classification: no prior art located, but the σ ≠ 0 half is a
  natural completing-the-square argument that may be folklore.
- **D1/D1⁺** and **G1**: the objects are weeks old; novelty is near-certain
  but untested by referees.

## Audit gaps

Three novelty agents (Monge–Ampère literature, reduction techniques, and the
HC₄/recent-arXiv sweep) died on quota or a stalled stream before reporting.
What is known from partial work: Jörgens–Calabi–Pogorelov (convex entire
solutions of det D²u = 1 are quadratic) does **not** apply — it needs
convexity/reality, and over C there are many non-quadratic polynomial
solutions (every Meng doubling). de Bondt's Theorem 4.2 is the algebraic
analogue and holds only for n ≤ 3 or K = R.

**Targeted web sweep (2026-09-01, for Theorem G).** A focused web-search sweep
was run over the specific bodies the earlier agents missed: (i) the projective
vanishing-Hessian corpus (Gordan–Noether; cubic-hypersurfaces-with-vanishing-
Hessian; wild forms / minimal border rank), (ii) affine differential geometry
(Li–Simon–Zhao–Hu, *Global Affine Differential Geometry of Hypersurfaces*;
developable / zero-Gaussian-curvature hypersurfaces), (iii) degenerate /
parabolic Monge–Ampère and improper affine spheres (Cheng–Yau; classification
of improper affine spheres with singularities; Bernstein-type theorems for
zero-Gaussian-curvature hypersurfaces, e.g. arXiv:2601.08124), and (iv) recent
HC/JC arXiv + MathWorld (confirming HC: true n=1, false n≥5, open n=4). RESULT:
**nothing subsuming Theorem G's inhomogeneous statement was located.** The
homogeneous case matches Identity E (known); the nonvanishing case is the
affine-sphere / Reilly–Fox / Mooney complement; the degenerate real Monge–
Ampère results are convex-analytic (not the complex-algebraic implication
B≡0 ⟹ det Hess≡0, which is even FALSE for non-polynomial algebraic functions,
so cannot live in the smooth/analytic corpus). CAVEAT: a web sweep is NOT
exhaustive — a zbMATH Open / MathSciNet search (MSC 53A15, 35J96) and an expert
referee pass are still required before Theorem G is claimed new. The
"no prior art located; pending expert review" hedge STANDS.

## 2026 COLLISION — three concurrent preprints (added 2026-12-10)

Between August and December 2026 three directly-relevant preprints appeared.
They are now cited in both manuscripts (`main_result.tex`, `theorem_G_paper.tex`).
Net effect: one project result (the Lemma-R derivation reformulation) is scooped;
the degree ≤ 4 and quadratic-pivot statements are overlapped; the headline
results (Theorem G, the all-degree pivot ⟹ JC₂ localization, the degree-5 rank-3
analysis over ℂ) are NOT subsumed.

**Ni, arXiv:2608.14217, *The Quartic Hessian Conjecture in Dimension Four* (2026).**
Over ℂ, no signature. Proves HC₄ in degree ≤ 4 (overlaps our Theorem B — keep ours
only as independent machine-verification, not a theorem) and a constant-direction
(pivot-type) result that requires deg Q ≤ 2 and bottoms out in known HC₂/HC₃ over a
function field, NOT JC₂. Has NO analogue of Theorem G. Does NOT do the
arbitrary-degree pivot ⟹ JC₂ localization. So our pivot trichotomy + localization
is not scooped by Ni.

**Liu, arXiv:2608.19112, *On the Hessian Conjecture in Lorentzian Signature* (2026).**
Real, Hessian index 1 throughout. Pivot ⟹ automorphism (Prop 2.5); complex
Hesse-system rank criterion (rank μ_φ ≤ 55 ⟺ complex pivot; this part general over
ℂ); HC for Lorentzian potentials with Hesse system of complex dim ≤ 4; the general
quintic. His ρ(f) = ⟨adj(Hess f)∇f, ∇f⟩ appears only as a local n = 2 lemma
(Lemma 4.6) — NOT the dimension-free rigidity of Theorem G. KEY (checked against
the full text, 2026-11-06): Liu's general-quintic / generic-rank-3 closure funnels
through §6 (singular residual) and its final branch — the apex-free DEVELOPABLE
surface (§6.4) — is excluded ONLY by the Lorentzian hypothesis: Prop 6.7 ("a
totally isotropic 2-plane is impossible for a real form of signature (3,1)"),
Lemma 6.10 ("the real Lorentzian form has Witt index one"), plus formally-real /
Lüroth-over-ℝ arguments. Over ℂ (and over ℝ in signature (2,2)) Witt index = 2, so
isotropic 2-planes exist and the exclusion collapses. His odd-degree essential-rank
bound (Lemma 1.6) also needs index 1. Hence our degree-5 rank-3 pivot-free ℂ
analysis addresses exactly the case his method cannot reach — NOT scooped.
(Signature-free pieces: Prop 5.4 first part — deg ≥ 5 ⟹ ℋ_φ has a rank-1 quadric;
Thm 5.8 split — are index-free but yield no quintic pivot, since a quintic is never
base-point-free, so Thm 5.8's hypothesis fails.)

**Adamus–Hajto, arXiv:2610.36736, *The Legendre potential and invertibility
criteria for gradient Keller maps* (v3, 2026-12-01).** Over an algebraically closed
field of char 0. With the Legendre transform h*, g = ⟨X,∇h⟩ − h and the Nambu
derivations of ∇h: ∇h is a polynomial automorphism ⟺ g lies in the algebra
generated by ∂ᵢh (then g = h*(∂h)), plus a finite differential-order criterion.
**This SCOOPS our Lemma R** (the (a)⇔(b) membership f ∈ ℂ[∇f] + the derivation
framing). Lemma R is now demoted in `main_result.tex §sec:reform` to an exposition
citing \cite{AdamusHajto,vandenEssenBook}, claiming no priority. They explicitly do
NOT settle JC₂ or HC₄.

**Theorem G novelty re-checked (2026-12-10).** A fresh web + arXiv + research-index
sweep against all three 2026 papers and the affine-sphere / equiaffine-isoparametric
/ improper-affine-sphere / developable-hypersurface corpus again found nothing
subsuming Theorem G's inhomogeneous, over-ℂ, complementary-vanishing statement. The
honest ceiling is UNCHANGED: a web/arXiv sweep is not exhaustive; a zbMATH Open /
MathSciNet search (MSC 53A15, 35J96, 14R15) and an expert referee remain the final
gate before the novelty of Theorem G is asserted. This is a human step and is the
single make-or-break item for the paper's headline.

## OUTREACH LOG (validation emails)
- 2026-12-10 SENT: Dr. Connor Mooney (UCI, Monge-Ampere) — mooneycr@uci.edu — awaiting reply.
- 2026-12-10 SENT: Dr. John Loftin (Rutgers-Newark, affine spheres) — loftin@rutgers.edu.
  - 2026-12-11 DECLINE: replied "I don't have any expertise in this particular problem. Good luck." Do NOT re-contact. No reply sent.
- 2026-12-11 SENT (batch 2, natural-voice, theorem_G_paper.pdf attached):
  - Prof. Arno van den Essen (Radboud, NL; JC-book author, active 2026) — essen@math.ru.nl
  - Prof. David Wright (WashU, US, emeritus; JC / ideal-membership / formal inverse) — wright@wustl.edu
  - Prof. Gene Freudenburg (W. Michigan, US; LND book) — gene.freudenburg@wmich.edu
  - Prof. Zbigniew Jelonek (IMPAN, Poland; polynomial maps) — zjelonek@impan.pl
  - DO-NOT-CONTACT: Wenhua Zhao (ISU) deceased 2023-12-23; the wzhao@ilstu.edu listing is stale. de Bondt: only a 2012 address found, unverified, not contacted.
