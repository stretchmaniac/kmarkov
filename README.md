$k$-Markov Triple Generator
===

This library generates integer triple solutions $(a,b,c)\in \mathbb{Z}^3$ to the equation 

$$a^2+b^2+c^2+k(ab+bc+ca)=3(k+1)abc\,,$$

for fixed $k\in \mathbb{Z}$.
This is a specialization of a Diophantine equation posed by Gyoda and Matushita ("Generalization Of Markov Diophantine Equation
Via Generalized Cluster Algebra" in 2020). 
Setting $k=0$ recovers the usual Markov equation $a^2+b^2+c^2=3abc$.

A complete characterization of all triples for all $k$ can be found on the `proofs.md` page, found [here](proofs.md).

All numbers have unlimited precision (subject to memory, of course). 
Intermediate $k$-Markov numbers are automatically cached, if you should find yourself in a situation where the magnitude of triple is large enough such that arithmetic becomes expensive.

All triples are generated via Vieta jumps. 
This should, in general, be very fast.

## Installation
For usage in your project:
```
pip install git+https://github.com/stretchmaniac/kmarkov.git
```

To build/test this package, setup a clean virtual environment
```
python -m venv .venv
```
Then install in editable mode:
```
pip install -e .
```

## Basic usage

```python
from kmarkov import KMarkov

km = KMarkov(k=1)

# generate the first 5 triples
triplesInOrder = km.enumerateNTriples(5)
print(triplesInOrder)
# output: [(0, 0, 0), (1, 1, 1), (1, 3, 1), (1, 13, 3), (1, 61, 13)]

# generate the first 5 non-degenerate triples
triplesNonDegenerate = km.enumerateNTriples(
    5,
    None, 
    lambda triple: not km.isDegenerate(triple)
)
print(triplesNonDegenerate)
# output: [(1, 13, 3), (1, 61, 13), (13, 217, 3), (1, 291, 61), (1, 1393, 291)]

# find the triple at a particular Farey index
triple37 = km.tripleAtFareyIndex(3, 7, (1, 13, 3))
print(triple37)
# output: (4683, 360517, 13)

# find the Farey index of a particular triple
pq = km.tripleToFareyIndex((4683, 360517, 13))
print(pq)
# output: (3, 7)

# list some of the (infinitely-many) triples in the k=-1 case which are not a part of an infinite tree
kmN2 = KMarkov(-1)
singles = kmN2.enumerateSingletonOrIsolatedTriples(5)
print(singles)
# output: [(0, 0, 0), (-1, -1, -1), (1, 1, 1), (-2, -2, -2), (2, 2, 2)]
```

Running Tests
---
This library uses `pytest`. 
Run the command `pytest` from a terminal within the `tests` directory.

`KMarkov` Reference
---
```python
# Specifies whether a triple is a singleton (connected component consists of one triple).
def isSingleton(self, triple: Triple) -> bool
```
```python
# Specifies whether a triple is a part of an isolated pair (connected component consists of two triples).
def inIsolatedPair(self, triple: Triple) -> bool
```
```python
# Specifies that a triple is a left-most root of a full, infinite binary tree.
def isBinaryRoot(self, triple: Triple) -> bool
```
```python
# Specifies whether a triple is NOT equal to or the child of a binary root triple.
def isDegenerate(self, triple: Triple) -> bool
```
```python
def isNonDegenerate(self, triple: Triple) -> bool
```
```python
# Specifies whether a triple has no parent triple.
# Note that both triples in an isolated pair are considered to be terminal.
def isTerminal(self, triple: Triple) -> bool
```
```python
# Determines whether the specified triple (a,b,c) satisfies the k-Markov equation:
#   a^2 + b^2 + c^2 + k(ab + bc + ca) = 3(k+1)abc
def isTriple(self, triple: Triple) -> bool
```
```python
# Produces a list of N distinct triple solutions, in increasing order of magnitude. 
# rootTriple (optional): If provided, only triples which are children of rootTriple will be included.
#                        Triples which form an isolated pair are considered children of each other.
# filterFunc (optional): If provided, only triples satisfying filterFunc(triple) == True
#                        will be included.  
def enumerateNTriples(self, 
                        N: int, 
                        rootTriple: Triple | None = None, 
                        filterFunc: Callable[[Triple], bool] | None = None) -> list[Triple]
```
```python
# Produces a list of all triples (a,b,c) satisfying the k-Markov equation 
# with magnitude |(a,b,c)| = max(|a|, |b|, |c|) less than or equal to the specified bound.
# The returned list will be sorted in order of increasing magnitude.
# bound: The maximum magnitude of triple.
# rootTriple (optional): If provided, only triples which are children of rootTriple will be included.
#                        Triples which form an isolated pair are considered children of each other.
# filterFunc (optional): If provided, only triples for which filterFunc(triple) == True are included. 
def enumerateTriplesOfBoundedMagnitude(self, 
                                        bound: int, 
                                        rootTriple: Triple | None = None, 
                                        filterFunc: Callable[[Triple], bool] | None = None) -> list[Triple]
```
```python 
# Retrieves the triple at the specified Farey index with respect to a particular root triple.
# None is returned if p and q don't meet the requirements or rootTriple is not a part of an infinite full binary tree.
# p, q: Two non-negative relatively prime integers such that 0 < p/q < 1.
# rootTriple: A triple which is an element of a full infinite binary tree of triples.
#             This triple will be assigned the Farey triple (0/1, 1/2, 1/1). The Farey tree 
#             will be superimposed on the k-Markov tree at this location, and the triple occupying 
#             the spot of the Farey triple (_, p/q, _) will be returned.
def tripleAtFareyIndex(self, p: int, q: int, rootTriple: Triple) -> Triple | None
```
```python
# Retrieves the triple reachable from rootTriple by a series of "left child" or "right child"
# moves. None is returned if route is malformed or rootTriple is not a part of an infinite full binary tree.
# route: This is a list [r0, l0, r1, l1, r2, l2, ...] which means start at the root triple, go to the 
#        right child r0 times, go to the left child l0 times, go to the right child r1 times, etc. until
#        the list is exhausted. The empty list is not a valid route; use [0].
# rootTriple: The triple to start at. This must be a triple in an infinite full binary tree.
def tripleByRoute(self, route: list[int], rootTriple: Triple) -> Triple | None
```
```python
# Generates a list of all triples starting at rootTriple and proceeding along the route specified.
# route: This is a list [r0, l0, r1, l1, r2, l2, ...] which means start at the root triple, go to the 
#        right child r0 times, go to the left child l0 times, go to the right child r1 times, etc. until
#        the list is exhausted. The empty list is not a valid route; use [0].
# rootTriple: The triple to start at. This must be a triple in an infinite full binary tree.
def enumerateTriplesAlongRoute(self, route: list[int], rootTriple: Triple) -> list[Triple] | None
```
```python
# Generates a list of triples beginning with rootTriple and proceeding to the triple 
# at Farey index (p,q) with respect to rootTriple.
# None is returned if p and q don't meet the requirements or rootTriple is not a part of an infinite full binary tree.
# p, q: Two non-negative relatively prime integers such that 0 < p/q < 1.
# rootTriple: The triple to start at. This must be a triple in an infinite full binary tree.
def enumerateTriplesToFareyIndex(self, p: int, q: int, rootTriple: Triple) -> list[Triple] | None
```
```python
# Computes the Farey index of a triple with respect to the root of its infinite full binary tree.
# If triple is not a k-Markov triple, or is degenerate, None is returned.
def tripleToFareyIndex(self, triple: Triple) -> tuple[int, int] | None
```
```python
# Computes the route of a triple with respect to the root of its infinite full binary tree.
# If triple is not a k-Markov triple, or is degenerate, None is returned.
def tripleToRoute(self, triple: Triple) -> list[int] | None
```
```python
# Enumerates the first N singleton or isolated pair triples in ascending order of 
# magnitude. If there are not N total singleton or isolated pair triples, then 
# a list of length less than N will be returned.
# N: The number of triples to enumerate
# filterFunc: If not None, only triples with filterFunc(triple) == true will be included.
def enumerateSingletonOrIsolatedTriples(self, N: int, filterFunc: Callable[[Triple], bool] | None = None) -> list[Triple]
```
```python
# Enumerates N binary root triples (those which are the roots of full infinite binary trees).
# The triples are returned in ascending order in magnitude of their respective *terminal* triples.
# If there are not N total binary root triples, then a list of length less than N will be returned.
# N: The number of triples to enumerate
# filterFunc: If not None, only triples with filterFunc(triple) == true will be included.
def enumerateBinaryRootTriples(self, N: int, filterFunc: Callable[[Triple], bool] | None = None) -> list[Triple]
```
```python
# Enumerates N degenerate triples (those that are not equal to or children of binary root triples)
# which are not singleton or isolated pair triples.
# The triples are returned in ascending order in magnitude of their respective *terminal* triples.
# If there are not N total degenerate triples, then a list of length less than N will be returned.
# N: The number of triples to enumerate
# filterFunc: If not None, only triples with filterFunc(triple) == true will be included.
def enumerateDegenerateNonSingleOrIsolatedTriples(self, N: int, filterFunc: Callable[[Triple], bool] | None = None)
```
```python
# Generates the route starting at originTriple and ending at destTriple.
# None is returned if no such route exists.
def routeBetween(self, originTriple: Triple, destTriple: Triple) -> list[int] | None
```
```python
# Gives the triple formed by performing a Vieta jump on the first entry of (a, b, c).
# Returns the triple (a', b, c).
def vietaJumpLeft(self, triple: Triple) -> Triple
```
```python
# Gives the triple formed by performing a Vieta jump on the middle entry of (a, b, c).
# Returns the triple (a, b', c).
def vietaJumpMiddle(self, triple: Triple) -> Triple
```
```python
# Gives the triple formed by performing a Vieta jump on the right entry of (a, b, c).
# Returns the triple (a, b, c').
def vietaJumpRight(self, triple: Triple) -> Triple
```
```python
# Generates a latex tree of triples for use in the "forest" package.
# rootTriple: The subtree to generate. May be degenerate.
# nodeCriteria: Any subtree of a triple with nodeCriteria(triple) == false will not 
#               be included in the output.
def generateLaTeXTree(self, rootTriple: Triple, nodeCriteria: Callable[[Triple, int], bool]) -> str
```