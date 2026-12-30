# Finding the six arrows

The first line of [hits5.txt](hits5.txt) suggested the arrows and their weights in [Section 13](../main.pdf#page=30). The search used ordinary potentials in characteristic 101. The [earlier calculation](../versions/ordinary-potential/paper.pdf#page=15) uses $W_0+y^4$. The main paper uses the cyclic derivatives of $W_0$ and adds $y^3$ to the relation at $y$. This removes the factor of four and works in every characteristic. The mathematical verification is independent of the search.

## What was searched

Use dimension vector $(2,2)$ and basis weights $(0,0)$ and $(0,1)$. For an arrow of weight $w$ from $s$ to $t$, the four scalar variations have weights $j-i-w$ for an input of weight $i$ and an output of weight $j$. The three types below encode their multiplicities.

| Token | Arrow | Contribution to the character |
| --- | --- | --- |
| `Aj` | loop at the first vertex | $4t^j$ |
| `Bj` | loop at the second vertex | $t^{j-1}+2t^j+t^{j+1}$ |
| `Cj` | either direction between the vertices | $2t^j+2t^{j+1}$ |

The loop weight is $-j$. The crossing arrow has weight $-j$ in the forward direction and $-j-1$ in the reverse direction.

For a representation with only scalar endomorphisms, subtract $5+t+t^{-1}$ for infinitesimal changes of basis modulo scalars. A nonsingular transverse Hessian of a potential of weight $-4$ requires the remaining multiplicities in degrees $j$ and $4-j$ to agree. See [Proposition 11.2](../main.pdf#page=28) for a consequence of this symmetry.

[weights.py](weights.py) enumerates multisets of at most nine arrows satisfying this symmetry and nonnegative multiplicities. It ranges over indices $0,\ldots,4$ for A, $-1,\ldots,5$ for B and $-1,\ldots,4$ for C. It requires at least one crossing arrow with index $-1$ or $0$, and at least two if there is no loop `A0`. These are choices for the search. The direct enumeration reproduces all 851 lines of the original solver input.

[search.cpp](search.cpp) tries the orientations, samples matrices compatible with the weights over the field of 101 elements, and keeps those with seven-dimensional infinitesimal orbit. It enumerates cycles up to rotation, computes first and second derivatives of the traces, eliminates the gradients by row operations, and takes a random linear combination of the resulting Hessians for which the gradient vanishes. A hit has Hessian rank $4N-7$ for $N$ arrows. This test can miss examples. It gives no minimality result.

## Replay

From this directory, use Python 3.9 or newer and a C++17 compiler.

```sh
python3 weights.py > regenerated.txt
cmp weights.txt regenerated.txt
c++ -O3 -std=c++17 search.cpp -o search
./search 5 197 < weights.txt > replay.txt
cmp hits5.txt replay.txt
```

With word length at most five and seed 197, the run tests 8,630 oriented inputs. It retains 5,795 with scalar endomorphisms and finds 121 hits. Each line records the number of arrows, the first successful length, the weight tokens, the oriented arrows with weights, and the rank of the list of gradients. The vertices in the output are numbered 0 and 1. For the first hit the arrows in order are $x,y,h,p,q,r$ in the paper's notation.
