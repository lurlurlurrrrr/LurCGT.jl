# Symmetries

LurCGT represents each symmetry family by a Julia type. Pass the type, rather
than an instance, to functions such as `dimension` and `get_dualq`. Non-Abelian
irreducible representations (irreps) are identified by integer q-label tuples
in Dynkin-node order. The tuple length is the rank of the family, and entries
are Dynkin labels.

```@docs
LurCGT
Symmetry
AbelianSymm
NonabelianSymm
Z
U1
SU
SO
Sp
G2
F4
E6
E7
E8
add_qn
get_dualq
isabelian
nzops
totxt
dimension
VERBOSE
```

## Implemented representation families

The classical families use a type parameter to set their size:

- `SU{N}` represents ``\mathrm{SU}(N)``; q-labels have `N-1` entries.
- `SO{N}` represents the orthogonal Lie algebra of ``\mathrm{SO}(N)``; q-labels
  have `div(N, 2)` entries.
- `Sp{N}` represents the compact symplectic family with even defining
  dimension `N`; q-labels have `N ÷ 2` entries.

In `SO{N}`, the final fundamental label for odd `N` is the spin irrep. For even
`N`, the final two labels are the two half-spin irreps. These are valid
representations of the corresponding Lie algebras (or Spin groups); spin
representations do not descend to representations of the group ``\mathrm{SO}(N)``
itself. For example:

```julia
dimension(SO{5}, (0, 1))       # 4-dimensional spin irrep
dimension(SO{7}, (0, 0, 1))   # 8-dimensional spin irrep
dimension(SO{8}, (0, 0, 1, 0)) # 8-dimensional half-spin irrep
dimension(SO{8}, (0, 0, 0, 1)) # the other half-spin irrep
```

The exceptional families `G2`, `F4`, `E6`, and `E7` are also supported for
irrep construction. Their fundamental q-labels are the unit vectors in the
listed node order; the dimensions below give a quick guide to that ordering.

| Family | Fundamental irrep dimensions, in node order |
| --- | --- |
| `G2` | 7, 14 |
| `F4` | 52, 1274, 273, 26 |
| `E6` | 27, 78, 351, 2925, 351, 27 |
| `E7` | 133, 912, 8645, 365750, 27664, 1539, 56 |

For the exceptional Dynkin labels, the E-family diagram is numbered along
`1–3–4–5–6–7`, with node `2` attached to node `4` (omit node `7` for `E6`).
The `F4` chain is `1–2–3–4`, with nodes 1 and 2 long and nodes 3 and 4 short.
For `G2`, node 1 is short and node 2 is long.

`E8` is not an officially supported symmetry family. Although `E8.jl` defines
basic placeholder metadata, weight-coordinate conversions and irrep
construction are not implemented. Its source file and exported type should not
be taken as a promise of supported E8 operations.

## Dimensions and caching

`dimension(S, q)` returns the dimension for symmetry type `S` and q-label `q`.
It constructs or loads the exact irrep data as needed; generated representation
data is cached in SQLite. For example:

```julia
dimension(F4, (0, 0, 0, 1)) # 26
dimension(E6, (0, 1, 0, 0, 0, 0)) # 78
dimension(E7, (0, 0, 0, 0, 0, 0, 1)) # 56
```

The Abelian families `Z{N}` and `U1` have one-dimensional irreps. Their
q-labels are charges rather than Dynkin labels.
