# Orlov geometricity over fields

**[Read the main paper](main.pdf) · [TeX](main.tex) · [All papers](INDEX.md) · [Research summary](papers/Orlov-research-summary.md)**

## Nongeometric smooth proper categories

[Orlov’s Question 4.4](https://arxiv.org/pdf/1402.7364#page=26) asks whether a smooth proper noncommutative scheme can fail to be geometric. The main paper constructs, over every field $k$, a smooth proper $k$-linear stable category $\mathcal C$ with $K_{-1}(\mathcal C)\cong\mathbb Z/2$. Such a category cannot occur as an admissible component of the perfect complexes on a smooth projective scheme.

More generally, any finite abelian group occurs in any prescribed negative degree with vanishing below that degree. The same examples satisfy the integral Künneth formula for algebraic $K$-theory with every small $k$-linear stable category.

These are preliminary manuscripts from the Astra 6.3 session. OpenAI Codex developed the mathematical arguments and generated the manuscripts. They have not been independently reviewed. The main paper requires no other manuscript in the collection.

## From an exceptional object to a negative class

In the six-arrow example, the graded endomorphisms of a module $U$ are $H(U,U)\simeq k\oplus\xi^4[-3]$, where $\xi\in\operatorname{Perf}(B\mathbb G_m)$ is the weight-one line in degree zero. Since $H(U,U)_0=k$, the object $U$ is exceptional. The changes of scalars $\xi\mapsto k[1]$ and $\xi\mapsto k$ give spherical objects $U_-\in\mathcal D_-$ and $U_+\in\mathcal D_+$ of dimensions $-1$ and $3$, respectively.

Put $\mathcal P_i=\mathcal D_i/\operatorname{thick}(U_i)$ and $\mathcal Q_2=\operatorname{Perf}(k[\beta^{\pm1}])$, $|\beta|=2$. The functors $\operatorname{Hom}(U_i,-)$ induce localizations $p_i\colon\mathcal P_i\to\mathcal Q_2$. We take their pullback

$$
\mathcal C_2=\mathcal P_-\times_{\mathcal Q_2}\mathcal P_+.
$$

The signed rank of $p_i(\bar X)$ is $\chi(U_i,X)$. Both rank maps have image $2\mathbb Z$, so the boundary of the free periodic module generates $K_{-1}(\mathcal C_2)\cong\mathbb Z/2$.

| Where to read | What is proved |
| --- | --- |
| [Theorem A and the pullback](main.pdf#page=1) and [the two functors](main.pdf#page=2) | Formula (1.1) defines $\mathcal C_m$ and (1.3) gives the two localizations used in the pullback |
| [Deduction of Theorem A](main.pdf#page=3) | Theorem B computes the negative groups of the pullback and its tensor powers. Proposition 1.4 supplies the spherical objects |
| [Strategy for Theorem B](main.pdf#page=4) and [strategy for Proposition 1.4](main.pdf#page=5) | The two proof sketches explain how the negative class arises and how to construct the required pair |
| [Sections 2–4](main.pdf#page=6) | Restriction gives the localizations. The pullback is smooth and proper, and the boundary generates the entire first negative group |
| [Theorem C](main.pdf#page=5) and [Section 5](main.pdf#page=14) | Change of scalars takes the trace line $\xi^c[-q]$ to $k[rc-q]$ and preserves the perfect pairings |
| [Sections 7–10](main.pdf#page=18) | Starting with a rigid quiver representation, [Theorem D](main.pdf#page=23) constructs the relative object and proves the trace pairing |
| [Proposition 11.1](main.pdf#page=27) and [Section 13](main.pdf#page=30) | The six matrices, their linearization in every characteristic and the two Euler images give the example of order two |
| [Section 6](main.pdf#page=16), [Section 12](main.pdf#page=28) and [Section 14](main.pdf#page=32) | Projection of an exceptional cycle and integral equations with prescribed derivatives give arbitrary orders |
| [Section 15](main.pdf#page=33) | Both constructions can start with ordinary weight-graded algebras. The algebra for the order-two example has dimension 3854 |

For the counterexample alone, read the introduction, Sections 2–5 and 7–10, Proposition 11.1 and Section 13. [Corollary 13.6](main.pdf#page=31) gives the conclusion.

## Related manuscripts

- [154](papers/The-integral-motive-of-a-spherical-gluing.pdf) classifies the integral motives obtained by rescaling $\beta\mapsto\lambda\beta$ in one of the two functors before taking the pullback. The invariant is the square class of $\lambda$.
- [155](papers/Finite-abelian-groups-in-negative-K-theory.pdf#page=24) gives an explicit formula for the equations over the integers.
- [153](papers/A-smooth-proper-category-with-nonzero-negative-K-theory.pdf) and [152](papers/A-counterexample-to-geometricity.pdf) are the earlier six-arrow and 38-arrow manuscripts.
- The [exploratory search](search/README.md) records how the six arrows were found. The [expanded first example](versions/expanded/paper.pdf), [ordinary potential](versions/ordinary-potential/paper.pdf) and [homotopy K-theory draft](versions/homotopy-k/paper.pdf) are retained as research history.

[Paper 156](papers/Spherical-objects-by-change-of-scalars.pdf) contains the main paper in the series layout. The page numbers above refer to the PDF at the root of the repository.

## Reading the collection

[The index](INDEX.md) lists the papers by manuscript number. [The research summary](papers/Orlov-research-summary.md) groups them by subject and records dependencies, hypotheses and attributions. Earlier papers are retained as research history. Some develop conditional results or record questions addressed by later drafts.

- For the integral criterion, begin with [02](papers/Orlov-research-summary.md#p02), then [134](papers/Orlov-research-summary.md#p134) on field motives.
- For negative groups, begin with [23](papers/Orlov-research-summary.md#p23) and [36](papers/Orlov-research-summary.md#p36).
- For Calabi–Yau categories and geometricity, see [34](papers/Orlov-research-summary.md#p34) and [35](papers/Orlov-research-summary.md#p35).
- For diagonal dimension one, see [120](papers/Orlov-research-summary.md#p120).
- For height-one Künneth and the diagonal, see [149](papers/Orlov-research-summary.md#p149) and [150](papers/Orlov-research-summary.md#p150).
- For the relation of the Hochschild trace calculations to Brav–Gao–Wang, see the [attribution note](papers/Orlov-research-summary.md#bgw).

## Building the main paper

The main source has its own bibliography. Run the following command three times in the repository root with a standard TeX Live installation.

```sh
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode main.tex
```
