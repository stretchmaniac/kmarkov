from kmarkov.kmarkov import KMarkov
from kmarkov.triple_location import TripleLocation
from pathlib import Path
from kmarkov.triple_utils import tripleMagnitude, triplesEqual
from kmarkov.binary_tree import TreeNode
import math
import ast
from kmarkov.triple_utils import Triple

# generate files containing brute-forced lists of all k-markov triples, for testing purposes
def bruteSolutions(k: int) -> list[Triple]:
    # bigger the better, but I don't want to wait all day
    maxCheck = 5000
    res: set[Triple] = set([])
    for a in range(-maxCheck, maxCheck):
        for b in range(-maxCheck, maxCheck):
            # a^2 + b^2 + c^2 + k(ab + bc + ca) = 3(k+1)abc
            # c^2 + c(ka + kb - 3(k+1)ab) + a^2 + b^2 + kab = 0
            # discriminant is (ka + kb - 3(k+1)ab)^2 - 4(a^2 + b^2 + kab),
            # check if this is a square
            quadB = k*(a+b) - 3*(k+1)*a*b
            quadC = a**2 + b**2 + k*a*b
            discriminant = quadB**2 - 4*quadC
            if discriminant < 0:
                continue
            sqrt = math.isqrt(discriminant)
            if sqrt**2 == discriminant:
                c1 = (-quadB + sqrt) // 2
                c2 = (-quadB - sqrt) // 2
                # reducing modulo 2, we see that
                #   quadB = kab - 3(k+1)ab = kab + (k+1)ab = ab
                #   discriminant = (ab)^2 = ab
                # so mod 2, (-quadB + sqrt) is zero.
                triple1 = [a, b, c1]
                triple1.sort()
                triple2 = [a, b, c2]
                triple2.sort()
                res.add((triple1[0], triple1[1], triple1[2]))
                res.add((triple2[0], triple2[1], triple2[2]))
    result = list(res)
    result.sort()
    return result

kTests = [-100, -93, -64, -24, 25, 31, 74, 99, 101]
for i in range(-20, 20):
    kTests.append(i)
for k in kTests:
    fileName = f"./test_gen/k={k}.txt"
    path = Path(fileName)
    if not path.is_file():
        print(f"Computing brute-force k-Markov triples for k = {k}")
        bruteSols = bruteSolutions(k)
        with open(fileName, "w", encoding="utf-8") as file:
            file.write(str(bruteSols))

def test_kmarkovSolutions():
    for k in kTests:
        solStr = ""
        fileName = f"./test_gen/k={k}.txt"
        with open(fileName, "r", encoding="utf-8") as file:
            solStr = file.read()
        tupleList = ast.literal_eval(solStr)

        # k = -1 is the most trivial but also the slowest 
        if k == -1:
            tupleList = tupleList[0::100]

        markov = KMarkov(k)
        # make sure that every tuple found in tupleList exists
        for triple in tupleList:
            assert markov.isTriple(triple)
            # check that all vieta jumps result in a triple
            assert markov.isTriple(markov.vietaJumpLeft(triple))
            assert markov.isTriple(markov.vietaJumpMiddle(triple))
            assert markov.isTriple(markov.vietaJumpRight(triple))
            if markov.isSingleton(triple) or markov.inIsolatedPair(triple):
                # find the triple in the singleton or isolated triples
                found = False
                i = 0
                while True:
                    s = markov._nthSingleOrIsolatedTriple(i)
                    if s == None: 
                        break
                    elif triplesEqual(s, triple):
                        found = True
                        break
                    i += 1
                assert found
            else:
                # this triple should be present in _nthBinaryTree
                loc = TripleLocation(markov, triple)
                assert loc.tree != None
                if not loc.degenerate:
                    assert triplesEqual(triple, markov.tripleByRoute(loc.route, loc.tree.binaryTree.root.value)) #type: ignore
                    assert triplesEqual(triple, loc.matchingTreeNode.value)

def test_enumerateNTriples():
    km0 = KMarkov(0)
    # list only positive triples a couple ways
    nnEven1 = km0.enumerateNTriples(10, (1, 1, 1))
    nnEven2 = km0.enumerateNTriples(10, None, lambda t: min(t[0], t[1], t[2]) > 0)
    assert nnEven1 == nnEven2
    values = [triple[1] for triple in nnEven1]
    assert values == [1, 2, 5, 13, 29, 34, 89, 169, 194, 233]

    triples0 = km0.enumerateNTriples(10, (-1,-1,1))
    values0 = [triple[1] for triple in triples0]
    assert sorted(values0) == sorted([-1, -2, 2, -5, -5, 5, -13, -13, 13, -29])

    # check to make sure our subtrees work with singletons, isolated pairs and degenerates
    triples1 = km0.enumerateNTriples(2, (1, 2, 1))
    assert triples1 == [(1,2,1), (1,5,2)]
    triples2 = km0.enumerateNTriples(2, (1,5,2))
    assert triples2 == [(1,5,2), (1,13,5)]
    triple3 = km0.enumerateNTriples(200, (0,0,0))
    assert triple3 == [(0,0,0)]

    kmN2 = KMarkov(-2)
    triples4 = kmN2.enumerateNTriples(5, (1,1,0))
    triples5 = kmN2.enumerateNTriples(2, (1,1,1))
    assert triples4 == [(1,1,0), (1,1,1)]
    assert triples5 == [(1,1,1), (1,1,0)]
    triples6 = kmN2.enumerateNTriples(0, (1,1,0))
    triples7 = kmN2.enumerateNTriples(1, (1,1,1))
    assert triples6 == []
    assert triples7 == [(1,1,1)]

    kmN1 = KMarkov(-1)
    triples8 = kmN1.enumerateNTriples(5, (5, 5, 5), lambda t: True)
    assert triples8 == [(5,5,5)]

    triples9 = kmN2.enumerateNTriples(100)
    for i in range(len(triples9) - 1):
        t1 = triples9[i]
        t2 = triples9[i+1]
        assert tripleMagnitude(t1) <= tripleMagnitude(t2)
    
    assert sorted(triples9[0:6]) == sorted([(0,0,0), (-1,-1,0), (1,1,0), (1,1,1), (-2,-2,0), (2,2,0)])

    kmN3 = KMarkov(-3)
    triples10 = kmN3.enumerateNTriples(3, (1,-1,1))
    # k = -3 is the only k for which a child node (1, -1, 1) has magnitude equal to or smaller than its parent
    # (1,1,1) within an infinite tree. enumerateNTriples should NOT include the parent node.
    assert not (1, 1, 1) in triples10

    # check for any duplicates among all k
    def sortedTriple(triple: Triple) -> Triple:
        m = min(triple[0], triple[1], triple[2])
        M = max(triple[0], triple[1], triple[2])
        return (m, triple[0] + triple[1] + triple[2] - m - M, M)
    for k in range(-5, 6):
        km = KMarkov(k)
        triples = km.enumerateNTriples(100)
        sortedTriples = [sortedTriple(t) for t in triples]
        assert len(sortedTriples) == len(list(set(sortedTriples)))

def test_enumerateTriplesOfBoundedMagnitude():
    # test singleton and isolated pairs
    kmn2 = KMarkov(-2)
    t1 = kmn2.enumerateTriplesOfBoundedMagnitude(0, (1,1,0))
    assert len(t1) == 0
    t2 = kmn2.enumerateTriplesOfBoundedMagnitude(0, (1,1,1))
    assert len(t2) == 0
    t3 = kmn2.enumerateTriplesOfBoundedMagnitude(1, (1,1,0))
    assert sorted(t3) == sorted([(1,1,0), (1,1,1)])
    t4 = kmn2.enumerateTriplesOfBoundedMagnitude(1, (1,1,1))
    assert sorted(t4) == sorted([(1,1,0), (1,1,1)])

    t5 = kmn2.enumerateTriplesOfBoundedMagnitude(0)
    assert t5 == [(0,0,0)]

    km3 = KMarkov(3)
    t6 = km3.enumerateTriplesOfBoundedMagnitude(5)
    assert t6 == [(0,0,0), (1,1,1), (1,5,1)]

    km0 = KMarkov(0)
    t7 = km0.enumerateTriplesOfBoundedMagnitude(40, None, lambda t: min(t[0], t[1], t[2]) > 0)
    assert t7 == [(1,1,1),(1,2,1),(1,5,2),(1,13,5),(5,29,2),(1,34,13)]

    t8 = kmn2.enumerateTriplesOfBoundedMagnitude(5, (1,1,0), lambda t: min(t[0],t[1],t[2]) > 0)
    assert t8 == [(1,1,1)]

    kmn1 = KMarkov(-1)
    t9 = kmn1.enumerateTriplesOfBoundedMagnitude(3)
    assert sorted(t9) == sorted([(a,a,a) for a in range(-3,4)])

    t10 = km0.enumerateTriplesOfBoundedMagnitude(5, (1,2,1))
    assert t10 == [(1,2,1), (1,5,2)]
    t11 = km0.enumerateTriplesOfBoundedMagnitude(5, (1,1,1))
    assert t11 == [(1,1,1),(1,2,1),(1,5,2)]
    t12 = km0.enumerateTriplesOfBoundedMagnitude(5, (1,5,2))
    assert t12 == [(1,5,2)]

def test_tripleAtFareyIndex():
    km0 = KMarkov(0)
    # we already know that farey indexing works for binary trees (c.f. test_binary_tree),
    # so mostly check edge cases here
    assert km0.tripleAtFareyIndex(1,2,(1,5,2)) == (1,5,2)
    assert km0.tripleAtFareyIndex(1,2,(1,1,1)) == None
    assert km0.tripleAtFareyIndex(1,2,(1,2,1)) == None
    assert km0.tripleAtFareyIndex(-2,4,(1,5,2)) == None
    assert km0.tripleAtFareyIndex(1,2,(0,0,0)) == None
    assert km0.tripleAtFareyIndex(1,1,(1,6,2)) == None
    kmn1 = KMarkov(-1)
    assert kmn1.tripleAtFareyIndex(3,4,(3,3,3)) == None

def test_tripleByRoute():
    # similar to test_tripleAtFareyIndex, we already know that routes work 
    # with binary trees, just checking some edge cases 
    km0 = KMarkov(0)
    assert km0.tripleByRoute([0],(1,5,2)) == (1,5,2)
    assert km0.tripleByRoute([2,1], (1,5,2)) == (29,14701,169)
    assert km0.tripleByRoute([1], (1,34,13)) == (34,1325,13)
    assert km0.tripleByRoute([], (1,5,2)) == None
    assert km0.tripleByRoute([0],(1,1,1)) == None
    assert km0.tripleByRoute([0],(1,2,1)) == None
    assert km0.tripleByRoute([-1],(1,5,2)) == None
    assert km0.tripleByRoute([2],(0,0,0)) == None
    assert km0.tripleByRoute([0],(1,6,2)) == None
    kmn1 = KMarkov(-1)
    assert kmn1.tripleByRoute([1,2,1],(3,3,3)) == None

    for k in [-5,-4,-3,-2,0,1,2,3,4]:
        km = KMarkov(k)
        root = km.enumerateBinaryRootTriples(1)[0]
        assert km.isTriple(km.tripleByRoute([1,2,3,4,5], root)) #type:ignore

def test_enumerateTriplesAlongRoute():
    km0 = KMarkov(0)
    assert km0.enumerateTriplesAlongRoute([-1], (1,34,13)) == None
    assert km0.enumerateTriplesAlongRoute([], (1,5,2)) == None
    assert km0.enumerateTriplesAlongRoute([1,2], (0,0,0)) == None
    assert km0.enumerateTriplesAlongRoute([0,2,1], (1,5,2)) == [(1,5,2), (1,13,5), (1,34,13), (34, 1325, 13)]
    assert km0.enumerateTriplesAlongRoute([0,2], (1,13,5)) == [(1,13,5), (1,34,13), (1,89,34)]

def test_enumerateTriplesToFareyIndex():
    km0 = KMarkov(0)
    assert km0.enumerateTriplesToFareyIndex(-1, 0, (1,34,13)) == None
    assert km0.enumerateTriplesToFareyIndex(0, 0, (1,5,2)) == None
    assert km0.enumerateTriplesToFareyIndex(1, 2, (0,0,0)) == None
    pq = TreeNode.routeToFareyIndex([0,2,1])
    assert km0.enumerateTriplesToFareyIndex(pq[0], pq[1], (1,5,2)) == [(1,5,2), (1,13,5), (1,34,13), (34, 1325, 13)]
    pq2 = TreeNode.routeToFareyIndex([0,2])
    assert km0.enumerateTriplesToFareyIndex(pq2[0], pq2[1], (1,13,5)) == [(1,13,5), (1,34,13), (1,89,34)]

def test_tripleToFareyIndex():
    for k in range(-5, 6):
        km = KMarkov(k)
        triples = km.enumerateNTriples(50)
        for t in triples:
            loc = TripleLocation(km, t)
            if loc.tree == None or loc.degenerate:
                assert km.tripleToFareyIndex(t) == None
            else:
                root = loc.tree.binaryTree.rootValue()
                pq = km.tripleToFareyIndex(t)
                assert km.tripleAtFareyIndex(pq[0], pq[1], root) == t #type: ignore

def test_tripleToRoute():
    for k in range(-5, 6):
        km = KMarkov(k)
        triples = km.enumerateNTriples(50)
        for t in triples:
            loc = TripleLocation(km, t)
            if loc.tree == None or loc.degenerate:
                assert km.tripleToRoute(t) == None
            else:
                root = loc.tree.binaryTree.rootValue()
                route = km.tripleToRoute(t)
                assert km.tripleByRoute(route, root) == t #type: ignore

def test_enumerateSingletonOrIsolatedTriples():
    for k in range(-5, 6):
        km = KMarkov(k)
        triples = km.enumerateSingletonOrIsolatedTriples(100)
        for t in triples:
            assert km.isSingleton(t) or km.inIsolatedPair(t)
        for i in range(len(triples) - 1):
            t1 = triples[i]
            t2 = triples[i+1]
            assert tripleMagnitude(t1) <= tripleMagnitude(t2)
        for t in km.enumerateNTriples(100):
            if km.isSingleton(t) or km.inIsolatedPair(t):
                assert triples.index(t) != -1
    km0 = KMarkov(-1)
    assert km0.enumerateSingletonOrIsolatedTriples(3, lambda t: t[0] > 0) == [(1,1,1), (2,2,2), (3,3,3)]

def test_enumerateBinaryRootTriples():
    # test k = 0 specifically due to the dual tree situation
    km0 = KMarkov(0)
    bt = km0.enumerateBinaryRootTriples(5)
    assert sorted(bt) == sorted([(-1,-2,1), (1,5,2), (-1,-5,2)])
    bt2 = km0.enumerateBinaryRootTriples(5, lambda t: t[1] > 0)
    assert bt2 == [(1,5,2)]

    for k in range(-5, 6):
        km = KMarkov(k)
        bt = km.enumerateBinaryRootTriples(20)
        for t1 in bt:
            assert not km.isDegenerate(t1) and km.isBinaryRoot(t1)
    
    kmn2 = KMarkov(-2)
    bt3 = kmn2.enumerateBinaryRootTriples(5, lambda t: t[0] % 2 == 0)
    assert sorted(bt3) == sorted([(a,9*a*(a-1)**2, a*(4-3*a)) for a in range(-4, 8, 2) if a != 0])

def test_enumerateDegenerateTriples():
    km0 = KMarkov(0)
    bt = km0.enumerateDegenerateNonSingleOrIsolatedTriples(10)
    assert sorted(bt) == sorted([(1,1,1), (1,2,1), (-1,-1,1), (-1,2,-1)])

    km1 = KMarkov(1)
    assert len(km1.enumerateDegenerateNonSingleOrIsolatedTriples(10)) == 2

    for k in range(-5, 6):
        km = KMarkov(k)
        triples = km.enumerateDegenerateNonSingleOrIsolatedTriples(50)
        for triple in triples:
            assert km.isDegenerate(triple) and not km.isSingleton(triple) and not km.inIsolatedPair(triple)

def test_routeBetween():
    routePairs = [
        ([1], [2], [1]),
        ([0], [0], [0]),
        ([1,2,3], [1,2,4,5], [1,5]),
        ([6,2], [6,2,3], [3]),
        ([0,5], [0,7], [0,2]),
        ([2,4,1,2], [2,4,1,2,1], [1]),
        ([3,3,3], [3,3,3], [0])
    ]
    unroutablePairs = [
        ([1], [0,1]),
        ([1,2,3], [1,2,2,4]),
        ([0,5], [0,1,5])
    ]
    for k in range(-5, 6):
        km = KMarkov(k)
        for root in km.enumerateBinaryRootTriples(10):
            for (r1, r2, diff) in routePairs:
                t1 = km.tripleByRoute(r1, root)
                t2 = km.tripleByRoute(r2, root)
                assert t1 != None and t2 != None
                assert diff == km.routeBetween(t1, t2)
            for (r1, r2) in unroutablePairs:
                t1 = km.tripleByRoute(r1, root)
                t2 = km.tripleByRoute(r2, root)
                assert t1 != None and t2 != None
                assert km.routeBetween(t1, t2) == None
    km0 = KMarkov(0)
    assert km0.routeBetween((1,1,1), (1,2,1)) == None
    assert km0.routeBetween((0,0,0), (1,5,2)) == None
    assert km0.routeBetween((-1,-5,2), (1,5,2)) == None
    # test order independence
    assert km0.routeBetween((1,2,5), (13,34,1325)) == [0,2,1]

km = KMarkov(2)
print(km.generateLaTeXTree((-2,2,0), lambda t, d: d <= 4))
