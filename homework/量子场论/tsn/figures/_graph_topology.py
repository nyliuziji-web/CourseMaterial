#!/usr/bin/env python3
r"""Enumerate fixed-external-label scalar Feynman multigraphs.

Usage: python _graph_topology.py --check
Requires Python 3.10+ standard library. Internal vertices are unlabelled;
external fields are labelled separately. Parallel edges and optional loops
are retained. Outputs are topology counts and symmetry-factor histograms.
"""
from collections import Counter
from itertools import permutations
from math import factorial
import argparse


def external_partitions(count, valence):
    def visit(seq):
        if len(seq) == count:
            yield tuple(seq)
            return
        for vertex in range(1+max(seq, default=-1)+1):
            if seq.count(vertex) < valence:
                yield from visit(seq+[vertex])
    yield from visit([])


def adjacency_matrices(degrees, allow_loops):
    n = len(degrees)
    residual = list(degrees)
    matrix = [[0]*n for _ in range(n)]
    def row(i):
        if i == n:
            yield tuple(tuple(r) for r in matrix)
            return
        if sum(residual[i:]) % 2:
            return
        for loops in range(residual[i]//2+1 if allow_loops else 1):
            matrix[i][i] = loops
            needed = residual[i]-2*loops
            def distribute(j, left):
                if j == n:
                    if left == 0:
                        old = residual[i]; residual[i] = 0
                        yield from row(i+1)
                        residual[i] = old
                    return
                if left > sum(residual[j:]):
                    return
                for weight in range(min(left, residual[j])+1):
                    matrix[i][j] = matrix[j][i] = weight
                    residual[j] -= weight
                    yield from distribute(j+1, left-weight)
                    residual[j] += weight
                matrix[i][j] = matrix[j][i] = 0
            yield from distribute(i+1, needed)
        matrix[i][i] = 0
    yield from row(0)


def connected(matrix):
    seen = {0}; todo = [0]
    while todo:
        i = todo.pop()
        for j, weight in enumerate(matrix[i]):
            if weight and j not in seen:
                seen.add(j); todo.append(j)
    return len(seen) == len(matrix)


def enumerate_graphs(valence, external, vertices, loops):
    if vertices == 0:
        return Counter({1: 1}) if external == 2 else Counter()
    result = Counter()
    for attachment in external_partitions(external, valence):
        used = max(attachment)+1
        if used > vertices:
            continue
        degrees = [valence-attachment.count(i) for i in range(vertices)]
        if min(degrees) < 0 or sum(degrees) % 2:
            continue
        perms = [tuple(range(used))+p for p in permutations(range(used, vertices))]
        seen = set()
        for matrix in adjacency_matrices(degrees, loops):
            if not connected(matrix):
                continue
            encodings = [tuple(matrix[p[i]][p[j]] for i in range(vertices)
                               for j in range(i, vertices)) for p in perms]
            key = min(encodings)
            if key in seen:
                continue
            seen.add(key)
            aut = sum(k == encodings[0] for k in encodings)
            edge_symmetry = 1
            for i in range(vertices):
                edge_symmetry *= 2**matrix[i][i]*factorial(matrix[i][i])
                for j in range(i+1, vertices):
                    edge_symmetry *= factorial(matrix[i][j])
            result[aut*edge_symmetry] += 1
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true')
    args = parser.parse_args()
    if not args.check:
        parser.error('Supply --check to reproduce all homework tables')
    cases = [(3, 2, v, False) for v in (0, 2, 4, 6)]
    cases += [(3, 4, v, False) for v in (0, 2, 4, 6)]
    cases += [(4, 2, v, True) for v in range(6)]
    expected = [1, 1, 4, 22, 0, 3, 24, 213, 1, 1, 3, 10, 39, 174]
    for case, count in zip(cases, expected):
        histogram = enumerate_graphs(*case)
        assert sum(histogram.values()) == count, (case, histogram, count)
        print(f'valence={case[0]}, E={case[1]}, V={case[2]}, loops={case[3]}: '
              f'{count}; S histogram={dict(sorted(histogram.items()))}')
    expected_fifth = {2:1, 4:10, 6:1, 8:34, 12:3, 16:48, 24:17, 32:30, 48:24, 72:6}
    assert dict(histogram) == expected_fifth


if __name__ == '__main__':
    main()
