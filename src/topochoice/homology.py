"""A small simplicial-homology toolkit, written to be read.

Coefficients are integers mod a large prime P. That gives the same Betti numbers
as rational coefficients unless the homology has P-torsion, and it lets us tell
a degree of +1 from -1 (which mod 2 would not).

A complex is given by its facets (maximal faces); every subset of a facet is a
face. Faces are stored as sorted tuples of vertex indices, grouped by dimension.
"""

from __future__ import annotations

import itertools

P = 1_000_003  # a prime


def _sorted_with_sign(seq):
    """Sort a tuple of distinct items; return (sorted tuple, sign of the sorting permutation)."""
    seq = list(seq)
    sign = 1
    # bubble sort is fine for the tiny simplices we have, and makes the sign obvious
    for i in range(len(seq)):
        for j in range(len(seq) - 1 - i):
            if seq[j] > seq[j + 1]:
                seq[j], seq[j + 1] = seq[j + 1], seq[j]
                sign = -sign
    return tuple(seq), sign


def _reduce(columns):
    """Column-reduce a matrix over GF(P). Columns are dicts {row: value}.

    Returns {pivot_row: reduced column}; the rank is its length. Each reduced
    column's pivot is its largest row index, and pivots are distinct.
    """
    pivots = {}
    for col in columns:
        col = dict(col)
        while col:
            low = max(col)
            piv = pivots.get(low)
            if piv is None:
                pivots[low] = col
                break
            f = col[low] * pow(piv[low], -1, P) % P
            for r, v in piv.items():
                nv = (col.get(r, 0) - f * v) % P
                if nv:
                    col[r] = nv
                else:
                    col.pop(r, None)
    return pivots


def _residue(vec, pivots):
    """Reduce a vector modulo the span of the pivot columns.

    Going through pivot rows from the top down, each step clears one entry and
    only touches lower rows, so the result is the same whatever order the
    vector's terms come in: a canonical representative of its class.
    """
    v = dict(vec)
    for low in sorted(pivots, reverse=True):
        if v.get(low):
            piv = pivots[low]
            f = v[low] * pow(piv[low], -1, P) % P
            for r, val in piv.items():
                nv = (v.get(r, 0) - f * val) % P
                if nv:
                    v[r] = nv
                else:
                    v.pop(r, None)
    return v


def signed(x: int) -> int:
    """Map a residue mod P to the integer in (-P/2, P/2]."""
    x %= P
    return x - P if x > P // 2 else x


class SimplicialComplex:
    def __init__(self, facets, name: str = ""):
        self.name = name
        facets = [frozenset(f) for f in facets]
        self.facets = facets
        verts = sorted({v for f in facets for v in f})
        self.vertices = verts
        self.vindex = {v: i for i, v in enumerate(verts)}
        faces = set()
        for f in facets:
            idx = sorted(self.vindex[v] for v in f)
            for r in range(1, len(idx) + 1):
                faces.update(itertools.combinations(idx, r))
        self.dim = max(len(f) for f in faces) - 1
        self.faces = {d: sorted(f for f in faces if len(f) == d + 1) for d in range(self.dim + 1)}
        self.findex = {d: {f: i for i, f in enumerate(fs)} for d, fs in self.faces.items()}
        self._pivots = {}

    # ---------------------------------------------------------------- basics
    def f_vector(self):
        """Number of faces in each dimension."""
        return [len(self.faces[d]) for d in range(self.dim + 1)]

    def euler_characteristic(self):
        return sum((-1) ** d * n for d, n in enumerate(self.f_vector()))

    def is_face(self, vertex_labels) -> bool:
        idx = tuple(sorted(self.vindex[v] for v in set(vertex_labels)))
        return idx in self.findex.get(len(idx) - 1, {})

    def is_simplicial(self, vertex_map, target: "SimplicialComplex | None" = None) -> bool:
        """Does the vertex map send every simplex to a simplex?

        It is enough to check the facets, since the image of a face lies inside
        the image of any facet containing it, and faces of faces are faces.
        """
        target = target or self
        return all(target.is_face({vertex_map(v) for v in f}) for f in self.facets)

    def boundary_columns(self, d):
        """Columns of the boundary map from d-faces to (d-1)-faces."""
        if d <= 0 or d > self.dim:
            return []
        rows = self.findex[d - 1]
        cols = []
        for f in self.faces[d]:
            cols.append({rows[f[:i] + f[i + 1:]]: (1 if i % 2 == 0 else P - 1) for i in range(len(f))})
        return cols

    def boundary_pivots(self, d):
        if d not in self._pivots:
            self._pivots[d] = _reduce(self.boundary_columns(d))
        return self._pivots[d]

    def betti(self):
        """Betti numbers b_0, ..., b_dim (reduced coefficients mod P)."""
        rank = {d: len(self.boundary_pivots(d)) for d in range(1, self.dim + 1)}
        out = []
        for d in range(self.dim + 1):
            n = len(self.faces[d])
            out.append(n - rank.get(d, 0) - rank.get(d + 1, 0))
        return out

    # ---------------------------------------------------------------- cycles and degrees
    def cycle_basis(self, d):
        """A basis of the d-cycles, as chains {face index: coefficient}."""
        cols = self.boundary_columns(d) if d > 0 else [{} for _ in self.faces[0]]
        pivots, cycles = {}, []
        for j, col in enumerate(cols):
            col, comb = dict(col), {j: 1}
            while col:
                low = max(col)
                if low not in pivots:
                    pivots[low] = (col, comb)
                    break
                pcol, pcomb = pivots[low]
                f = col[low] * pow(pcol[low], -1, P) % P
                for r, v in pcol.items():
                    nv = (col.get(r, 0) - f * v) % P
                    col[r] = nv
                    if not nv:
                        del col[r]
                for r, v in pcomb.items():
                    nv = (comb.get(r, 0) - f * v) % P
                    comb[r] = nv
                    if not nv:
                        del comb[r]
            if not col:
                cycles.append(comb)
        return cycles

    def homology_generator(self, d):
        """A d-cycle that is not a boundary (assumes b_d >= 1)."""
        piv = self.boundary_pivots(d + 1) if d + 1 <= self.dim else {}
        for z in self.cycle_basis(d):
            if _residue(z, piv):
                return z
        raise ValueError(f"H_{d} is zero")

    def pushforward(self, chain, d, vertex_map, target: "SimplicialComplex"):
        """Image of a d-chain under the simplicial map given on vertex labels."""
        out = {}
        for i, c in chain.items():
            face = self.faces[d][i]
            img = [target.vindex[vertex_map(self.vertices[v])] for v in face]
            if len(set(img)) < len(img):
                continue  # the simplex collapses
            sface, sgn = _sorted_with_sign(img)
            j = target.findex[d].get(sface)
            if j is None:
                raise ValueError("not a simplicial map: a face is sent to a non-face")
            out[j] = (out.get(j, 0) + sgn * c) % P
        return {k: v for k, v in out.items() if v}

    def degree(self, vertex_map, d, target: "SimplicialComplex | None" = None, generator=None):
        """Degree of a simplicial map on H_d, when H_d is one-dimensional.

        The caller must make sure the map is simplicial (see ``is_simplicial``):
        only the faces in the generator's support are checked here.

        With z a generator, the map sends [z] to deg * [z]; we read deg off the
        canonical residues of z and its image modulo the boundaries.
        """
        target = target or self
        z = generator if generator is not None else self.homology_generator(d)
        piv = target.boundary_pivots(d + 1) if d + 1 <= target.dim else {}
        rz = _residue(z, piv)
        rg = _residue(self.pushforward(z, d, vertex_map, target), piv)
        if not rg:
            return 0
        r = max(rz)
        c = rg.get(r, 0) * pow(rz[r], -1, P) % P
        if {k: c * v % P for k, v in rz.items() if c * v % P} != rg:
            raise ValueError("image is not a multiple of the generator")
        return signed(c)
