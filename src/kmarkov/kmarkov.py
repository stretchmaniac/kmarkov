from kmarkov.binary_tree import BinaryTree, TreeNode
from kmarkov.kmarkov_tree import KMarkovTree
from collections.abc import Callable
from kmarkov.triple_location import TripleLocation
from typing import Any

import heapq

from kmarkov.triple_utils import Triple, tripleAllOnes, tripleMagnitude, triplesEqual

type _EnumerateHeapEntry = tuple[int, Triple, Callable[[], list[Any]]]

# The generalized Markov (k-Markov) equation:
#    a^2 + b^2 + c^2 + k(ab + bc + ca) = 3(k + 1)abc
# Written c^2 + x c + y = 0, for any solution
#    (a,b,c)  = (a, b, (-x + sqrt(x^2 - 4y))/2)
# we have another solution 
#    (a,b,c') = (a, b, (-x - sqrt(x^2 - 4y))/2).
# These two solutions are related by a "Vieta jump" on c. 
# More generally, beginning with a triple (a, b, c), one can perform a Vieta jump on 
# any of a, b or c and achieve another solution (a', b, c), (a, b', c) or (a, b, c')
# according to the following rules:
#   a' = 3bc - a + k(3bc - b - c)
#   b' = 3ca - b + k(3ca - c - a)
#   c' = 3ab - c + k(3ab - a - b).
#
# k-Markov solutions form the vertices of a graph where edges indicate Vieta jumps.
# A connected components is one of the following:
#   (1) A single triple, henceforth called a "singleton" triple
#   (2) A pair of triples, henceforth called an "isolated pair" of triples
#   (3) A full and infinite binary tree joined at the root to an end of a path graph.
#   (4) A pair of graphs of type (3) joined at the end of the path graph NOT attached to the binary tree.
#
# Here is the complete characterization of connected components among k-Markov triples.
# We write (1), (2), (3) or (4) to indicate which type of connected component it is, and write a
# "<" next to a node (like "(1,5,2)<") if the node is the root of a full and infinite binary tree.
# Edges are denoted by "--".
#   If k = -2, 
#      (1): (0, 0, 0)
#      (2): (1, 1, 0) -- (1, 1, 1)
#      For all integers a NOT in {0, 1}:
#         (3): (a, a, 0) -- (a, a(4-3a), a) -- (a, 9a(a-1)^2, a(4-3a))<
#   If k = -1,
#      For all integers a:
#         (1): (a, a, a)
#   If k = 0,
#      (1): (0, 0, 0)
#      (3): (1, 1, 1) -- (1, 2, 1) -- (1, 5, 2)<
#                      
#                     / (-1,2,-1) -- (-1, -5, 2)<
#      (4): (-1,-1,1)
#                     \ (-1, -2, 1)<
# 
#   If k = 2,
#      (1): (0, 0, 0)
#      (3): (1, 1, 1) -- (1, 4, 1) -- (1, 25, 4)<
#      For all positive integers a:
#         (3): (a, -a, 0) -- (a, -9a^2, -a)<
#   If k is NOT in {-2, -1, 0, 2}:
#      (1): (0, 0, 0)
#      (3): (1, 1, 1) -- (1, k + 2, 1) -- (1, 2k^2 + 6k + 5, k + 2)<
#
# Given a parent-child relationship between triples going left-to-right in the above diagrams:
#    1. The *magnitude* of a k-markov triple (a, b, c) is |(a,b,c)| = max(|a|, |b|, |c|).
#    2. A *terminal* k-markov triple is a triple with no parent. Note that both triples in an isolated pair are considered terminal.
#    3. A *binary root* k-markov triple is a left-most root of a full, infinite binary tree
#    4. A *degenerate* k-markov triple is one that is not equal to or the child of a binary root k-markov triple.
class KMarkov:
    def __init__(self, k: int):
        self.k = k
        # This is a lazily-evaluated dictionary of singletons and triples in isolated pairs,
        # i.e. triples in connected components of type (1) and (2).
        # The dictionary is keyed by a non-negative index n.
        # If self._singleOrIsolatedTriples[n] and self._singleOrIsolatedTriples[m] are both defined with m >= n, then
        #   |self._singleOrIsolatedTriples[n]| <= |self._singleOrIsolatedTriples[m]|.
        self._singleOrIsolatedTriples: dict[int, Triple] = dict()
        # This is a lazily-evaluated dictionary of triples that are connected via Vieta 
        # jump to infinitely-many other triples, i.e. triples in connected components of type (3).
        # The dictionary is keyed by a non-negative index n.
        # If self._trees[n] and self._trees[m] are both defined with m >= n, then 
        #   |unique terminal node of self._trees[n]| <= |unique terminal node of self._trees[m]|.
        self._trees: dict[int, KMarkovTree] = dict()
        # In the case of k = 0, there is a "dual tree" (type (4))
        self._dualTree: tuple[KMarkovTree, KMarkovTree] | None = None
        if k == 0:
            self._dualTree = (
                # Note that these share exactly one triple 
                KMarkovTree([(-1,-1,1), (-1,2,-1)], BinaryTree((-1, -5, 2), self._leftGenerate, self._rightGenerate)),
                KMarkovTree([(-1,-1,1)], BinaryTree((-1, -2, 1), self._leftGenerate, self._rightGenerate))
            )
    
    # Specifies whether a triple is a singleton (connected component consists of one triple).
    def isSingleton(self, triple: Triple):
        if triple[0] == 0 and triple[1] == 0 and triple[2] == 0:
            return True
        if self.k == -1:
            return triple[0] == triple[1] and triple[1] == triple[2]
    
    # Specifies whether a triple is a part of an isolated pair (connected component consists of two triples).
    def inIsolatedPair(self, triple: Triple):
        return self.k == -2 and (tripleAllOnes(triple) or triplesEqual(triple, (1,1,0)))
    
    # Specifies that a triple is a left-most root of a full, infinite binary tree.
    def isBinaryRoot(self, triple: Triple):
        if self.k == -2:
            # looking for (a, 9a(a-1)^2, a(4-3a)) for a not in {0, 1}
            minAbs = min(abs(triple[0]), abs(triple[1]), abs(triple[2]))
            a = triple[0] if abs(triple[0]) == minAbs else (
                    triple[1] if abs(triple[1]) == minAbs else triple[2]
            )
            return triplesEqual(triple, (a, 9*a*(a-1)**2, a*(4-3*a)))
        if self.k == -1:
            return False
        if self.k == 0:
            return triplesEqual(triple, (1,5,2)) or triplesEqual(triple, (-1, -5, 2)) or triplesEqual(triple, (-1, -2, 1))
        if self.k == 2:
            if triplesEqual(triple, (1, 25, 4)):
                return True
            # match (a, -9a^2, -a) for a > 0
            a = max(triple[0], triple[1], triple[2])
            return triplesEqual(triple, (a, -9*a**2, -a))
        # otherwise, match (1, 2k^2 + 6k + 5, k + 2)
        k = self.k
        return triplesEqual(triple, (1, 2*k**2 + 6*k + 5, k + 2))
    
    # Specifies whether a triple is NOT equal to or the child of a binary root triple.
    def isDegenerate(self, triple: Triple):
        # check for yourself that all terminal nodes are degenerate
        if self.isSingleton(triple) or self.inIsolatedPair(triple) or self.isTerminal(triple):
            return True
        # also check for yourself that all remaining degenerate triples have a repeated entry
        a, b, c = triple
        return (a == b or a == c or b == c) and self.isTriple(triple)
    
    def isNonDegenerate(self, triple: Triple):
        return self.isTriple(triple) and not self.isDegenerate(triple)
    
    # Specifies whether a triple has no parent triple.
    # Note that both triples in an isolated pair are considered to be terminal.
    def isTerminal(self, triple: Triple):
        if self.isSingleton(triple) or self.inIsolatedPair(triple):
            return True
        # Otherwise, this triple is in an infinite connected component (type 3 or 4)
        tripleIsOnes = tripleAllOnes(triple)
        if self.k == -2:
            a = (triple[0] + triple[1] + triple[2]) // 2
            # technically we can omit the a != 0 and a != 1 checks, but included for clarity
            return a != 0 and a != 1 and triplesEqual(triple, (a, a, 0))
        if self.k == -1:
            return False
        if self.k == 0:
            return tripleIsOnes or triplesEqual(triple, (-1,-1,1))
        if self.k == 2:
            if tripleIsOnes:
                return True
            a = tripleMagnitude(triple)
            return a > 0 and triplesEqual(triple, (a, -a, 0))
        return tripleIsOnes

    # Retrieves the KMarkovTree that has terminalTriple as its terminal 
    # triple (order of triple does not matter), or None if no such KMarkovTree exists.
    # The terminalTriple can uniquely determine the KMarkovTree, except in the case of k = 0
    # where terminalTriple == (-1, -1, 1). In this case, we provide the extra argument 
    # terminalChild to disambiguate. If k = 0 and terminalTriple = (-1, -1, 1) and terminalChild = None,
    # one of the two possible KMarkovTrees will be returned.
    def _treeFromTerminal(self, terminalTriple: Triple, terminalChild: Triple | None) -> KMarkovTree | None:
        if self.k == -2:
            # terminal triples of type (3) look like (a, a, 0) with a != 0 and a != 1
            a = (terminalTriple[0] + terminalTriple[1] + terminalTriple[2]) // 2
            if a != 1 and a != 0 and triplesEqual(terminalTriple, (a, a, 0)):
                # see _nthTree for index formula here 
                return self._nthTree(abs(2*a) - 2 - (1 if a > 0 else 0))
        elif self.k == -1:
            # there are no binary trees for k == -1
            return None
        elif self.k == 0:
            # 2 to choose from
            if triplesEqual(terminalTriple, (-1, -1, 1)):
                if terminalChild == None:
                    return self._dualTree[0]               #type: ignore
                if triplesEqual(terminalChild, (-1,2,-1)):
                    return self._dualTree[0]               #type: ignore
                return self._dualTree[1]                   #type: ignore
            if triplesEqual(terminalTriple, (1, 1, 1)):
                return self._nthTree(0)
        elif self.k == 2:
            # n = 0 is (1,1,1)
            # n > 0 is (n, -n, 0)
            if triplesEqual(terminalTriple, (1,1,1)):
                return self._nthTree(0)
            n = (abs(terminalTriple[0]) + abs(terminalTriple[1]) + abs(terminalTriple[2])) // 2
            if n > 0 and triplesEqual(terminalTriple, (n, -n, 0)):
                return self._nthTree(n)
        else:
            # one terminal triple: (1,1,1)
            if triplesEqual(terminalTriple, (1,1,1)):
                return self._nthTree(0)
            
        return None
    
    # Caches and returns the tree indexed by n, or None if there is no tree 
    # indexed by n. Recall that the n'th tree must have terminal node having smaller 
    # or equal magnitude than the m'th tree if n <= m.
    # Does not include dual trees.
    def _nthTree(self, n: int) -> KMarkovTree | None:
        if self.k == -2:
            # triples of the form (a, 9a(a-1)^2, a(4-3a)) generate full binary trees, so long 
            # as a != 0 and a != 1. Whenever a != 0 and a != 1, 9a(a-1)^2 is the largest element of the triple.
            # The full tree generation sequence is 
            #   (a, a, 0) --> (a, a(4-3a), a) --> (a, 9a(a-1)^2, a(4-3a))
            # The order (-1, 2, -2, 3, -3, 4, ...) is given by the function
            #    z --> (2*(z % 2) - 1) (1 + floor((z+1)/2))
            # which has inverse
            #    abs(2z) - 2 - (1 if z > 0 else 0)
            a = (2*(n % 2) - 1) * (1 + (n+1) // 2)
            return self._trees.setdefault(n, KMarkovTree(
                [(a, a, 0), (a, a*(4-3*a), a)],
                BinaryTree((a, 9*a*(a-1)**2, a*(4-3*a)), self._leftGenerate, self._rightGenerate),
            ))
        
        elif self.k == -1:
            # no trees for degenerate k = -1 case
            return None
        
        elif self.k == 0:
            # 1 trees total (the others are part of the dual tree)
            if n == 0:
                return self._trees.setdefault(n, KMarkovTree(
                    [(1,1,1), (1,2,1)],
                    BinaryTree((1, 5, 2), self._leftGenerate, self._rightGenerate)
                ))
            return None
        
        elif self.k == 2:
            # two cases: (a, -a, 0) -- (a, -9a^2, -a)< for all positive a,
            #            (1, 1, 1) -- (1, 4, 1) -- (1, 25, 4)<
            if n == 0:
                return self._trees.setdefault(n, KMarkovTree(
                    [(1,1,1), (1, 4, 1)],
                    BinaryTree((1, 25, 4), self._leftGenerate, self._rightGenerate)
                ))
            return self._trees.setdefault(n, KMarkovTree(
                [(n, -n, 0)],
                BinaryTree((n, -9*n**2, -n), self._leftGenerate, self._rightGenerate)
            ))
        

        # otherwise, just the single tree root       
        if n > 0:
            return None
        
        # (1, 1, 1) -- (1, k + 2, 1) -- (1, 2k^2 + 6k + 5, k + 2)<
        triple = (1, 2*self.k**2 + 6*self.k + 5, self.k + 2)
        return self._trees.setdefault(0, KMarkovTree(
            [(1, 1, 1), (1, self.k + 2, 1)],
            BinaryTree(triple, self._leftGenerate, self._rightGenerate)
        ))
    
    # Gets the n'th non-tree triple, in order of increasing magnitude.
    def _nthSingleOrIsolatedTriple(self, n: int) -> Triple | None:
        # every k has the singleton (0,0,0)
        if n == 0:
            return self._singleOrIsolatedTriples.setdefault(0, (0,0,0))
        
        # otherwise we have the following (additional) singleton/isolated triples:
        #  k = -2: (1,1,0), (1,1,1)
        #  k = -1: (a, a, a) for all integer a (careful not to duplicate (0,0,0))
        if self.k == -2 and n == 1 or n == 2:
            return self._singleOrIsolatedTriples.setdefault(n, (1, 1, n - 1))
        if self.k == -1:
            # the map z --> (2((z-1)%2) - 1) * (1 + floor((z-1)/2)) maps {1,2,3,...} to 
            # {-1, 1, -2, 2, -3, ...}
            a = (2 * ((n-1) % 2) - 1) * (1 + (n-1) // 2)
            return self._singleOrIsolatedTriples.setdefault(n, (a, a, a))
        
        return None
    
    # All triples (a, c, b) in any tree are required to have |c| >= max(|a|, |b|)
    def _leftGenerate(self, value: Triple):
        a, c, b = value
        # This is a vieta jump on b, but rearranging the triple to keep the maximum in the middle
        return (a, 3*a*c - b + self.k*(3*a*c - a - c), c)
    def _rightGenerate(self, value: Triple):
        a, c, b = value
        # This is a vieta jump on a, but rearranging the triple to keep the maximum in the middle
        return (c, 3*c*b - a + self.k*(3*c*b - c - b), b)
    
    # Determines whether the specified triple (a,b,c) satisfies the k-Markov equation:
    #   a^2 + b^2 + c^2 + k(ab + bc + ca) = 3(k+1)abc
    def isTriple(self, triple: Triple):
        a,b,c = triple
        return a**2 + b**2 + c**2 + self.k*(a*b + b*c + c*a) == 3*(self.k+1)*a*b*c
    
    def _printNotATripleError(self, functionName, errorTriple):
        print(f"Error ({functionName}): the specified triple {errorTriple} is not a k-Markov triple for k = {self.k}.")
    def _printTripleMustBeNonDegenerateError(self, functionName, errorTriple):
        print(f"Error ({functionName}): the specified triple {errorTriple} must not be degenerate.")
    def _printFareyPQError(self, functionName, errorP, errorQ):
        print(f"Error ({functionName}): the p and q specified ({errorP} and {errorQ}) must be relatively prime with 0 < p/q < 1.")
    def _printRouteFormatError(self, functionName, route):
        print(f"Error ({functionName}): the specified route {route} is not an integer list with a non-zero number of non-negative entries.")
    
    # Produces a list of N distinct triple solutions, in increasing order of magnitude. 
    # rootTriple (optional): If provided, only triples which are children of rootTriple will be included.
    #                        Triples which form an isolated pair are considered children of each other.
    # filterFunc (optional): If provided, only triples satisfying filterFunc(triple) == True
    #                        will be included.  
    def enumerateNTriples(self, 
                          N: int, 
                          rootTriple: Triple | None = None, 
                          filterFunc: Callable[[Triple], bool] | None = None) -> list[Triple]:
        
        # Special case if k == -2 and the root triple is one of our two isolated pair triplets.
        # In this case, we want to return both the triples. (Note both triples have same magnitude)
        if rootTriple != None and self.inIsolatedPair(rootTriple):
            otherTriple = (1,1,0) if tripleAllOnes(rootTriple) else (1,1,1)
            res = []
            for triple in [rootTriple, otherTriple]:
                if len(res) == N:
                    break
                if filterFunc == None or filterFunc(triple):
                    res.append(triple)
            return res

        # From here on, we can assume that k != -2 or that rootTriple is not (1,1,0) or (1,1,1)

        # We will hold all current triples with their subtrees (if applicable)
        # in a priority queue. An element in the priority queue is 
        #   (triple magnitude, triple, function returning further priority queue entries).
        # heapq sorts by first entry in the tuple.
        heap: list[_EnumerateHeapEntry]  = []

        nextNonTreeIndex = 0
        def nextNonTree() -> list[_EnumerateHeapEntry]:
            nonlocal nextNonTreeIndex
            s = self._nthSingleOrIsolatedTriple(nextNonTreeIndex)
            if s == None:
                return []
            nextNonTreeIndex += 1
            return [(abs(s[1]), s, nextNonTree)]
        
        def nextTreeNode(parentNode: TreeNode) -> list[_EnumerateHeapEntry]:
            left = parentNode.leftChild()
            lv = left.value
            right = parentNode.rightChild()
            rv = right.value
            return [
                (abs(lv[1]), lv, lambda: nextTreeNode(left)),
                (abs(rv[1]), rv, lambda: nextTreeNode(right))
            ]

        nextTreeIndex = 0
        def nextTree() -> list[_EnumerateHeapEntry]:
            nonlocal nextTreeIndex
            b = self._nthTree(nextTreeIndex)
            if b == None:
                return []
            nextTreeIndex += 1
            # we need to append the next tree on the *first* available triple 
            nextBinaryTreeAppended = False
            # add all degenerate triples and root of tree
            res = []
            # note that b.aboveBinaryRoot is always non-empty
            for d in b.aboveBinaryRoot:
                f = (lambda: []) if nextBinaryTreeAppended else (lambda: nextTree())
                nextBinaryTreeAppended = True
                res.append((abs(d[1]), d, f))
            
            t = b.binaryTree.root.value
            # add the children tree nodes as well
            res.append((abs(t[1]), t, lambda: nextTreeNode(b.binaryTree.root)))
            return res
        
        def nextDualTree() -> list[_EnumerateHeapEntry]:
            if self._dualTree == None:
                return []
            res = []
            tree1 = self._dualTree[0]
            tree2 = self._dualTree[1]
            res.append((abs(tree1.aboveBinaryRoot[0][1]), tree1.aboveBinaryRoot[0], lambda: []))
            for i in range(1, len(tree1.aboveBinaryRoot)):
                t = tree1.aboveBinaryRoot[i]
                res.append((abs(t[1]), t, lambda: []))
            for i in range(1, len(tree2.aboveBinaryRoot)):
                t = tree2.aboveBinaryRoot[i]
                res.append((abs(t[1]), t, lambda: []))
            t1 = tree1.binaryTree.root.value
            res.append((abs(t1[1]), t1, lambda: nextTreeNode(tree1.binaryTree.root)))
            t2 = tree2.binaryTree.root.value
            res.append((abs(t2[1]), t2, lambda: nextTreeNode(tree2.binaryTree.root)))
            return res

        if rootTriple != None:
            # check that this is a valid triple
            if not self.isTriple(rootTriple):
                self._printNotATripleError("enumerateNTriples", rootTriple)
                return []
            # special case for dual tree
            if self.k == 0 and triplesEqual(rootTriple, self._dualTree[0].aboveBinaryRoot[0]):  #type: ignore
                for item in nextDualTree():
                    heapq.heappush(heap, item)
            else:
                loc = TripleLocation(self, rootTriple)
                if loc.tree == None:
                    # this is a singleton; there are no other triples in its tree
                    return [rootTriple]
                if loc.degenerate:
                    # add all degenerates including rootTriple together with the root of the tree
                    for i in range(loc.pathLengthToTerminal - 1, len(loc.tree.aboveBinaryRoot)):
                        deg = loc.tree.aboveBinaryRoot[i]
                        heapq.heappush(heap, (abs(deg[1]), deg, lambda: []))
                    root = loc.tree.binaryTree.root
                    r = root.value
                    heapq.heappush(heap, (abs(r[1]), r, lambda: nextTreeNode(root)))
                else:
                    # just add rootTriple
                    trip = loc.matchingTreeNode.value
                    heapq.heappush(heap, (abs(trip[1]), trip, lambda: nextTreeNode(loc.matchingTreeNode)))
        else:
            # add the first singleton and first binary tree
            for item in nextTree():
                heapq.heappush(heap, item)
            for item in nextNonTree():
                heapq.heappush(heap, item)
            for item in nextDualTree():
                heapq.heappush(heap, item)

        sortedTriples = []
        while len(sortedTriples) < N and len(heap) > 0:
            # heap[0] is the minimal element
            smallestDeg, smallestTriple, newEntryFunc = heap[0]
            entries: list[_EnumerateHeapEntry] = newEntryFunc()
            if len(entries) == 0:
                heapq.heappop(heap)
            else:
                heapq.heapreplace(heap, entries[0])
                for i in range(1, len(entries)):
                    heapq.heappush(heap, entries[i])
            if filterFunc == None or filterFunc(smallestTriple):
                sortedTriples.append(smallestTriple)

        return sortedTriples
    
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
                                          filterFunc: Callable[[Triple], bool] | None = None):
        result: list[Triple] = []

        # special case when rootTriple is specified as one of isolated pair
        if rootTriple != None and self.inIsolatedPair(rootTriple):
            if bound < 1:
                return []
            return [t for t in [(1,1,0), (1,1,1)] if filterFunc == None or filterFunc(t)]

        def processTriple(triple: Triple):
            if tripleMagnitude(triple) <= bound and (filterFunc == None or filterFunc(triple)):
                result.append(triple)
        def processNonDegenerateNode(node: TreeNode):
            node.depthFirstTraversal(
                processTriple, 
                lambda triple, depth: tripleMagnitude(triple) <= bound
            )
        def processTree(tree: KMarkovTree, aboveRootStartIndex: int):
            for i in range(aboveRootStartIndex, len(tree.aboveBinaryRoot)):
                triple = tree.aboveBinaryRoot[i]
                processTriple(triple)
            processNonDegenerateNode(tree.binaryTree.root)

        if rootTriple != None:
            if not self.isTriple(rootTriple):
                self._printNotATripleError("enumerateTriplesAllEntriesBounded", rootTriple)
                return []
            # special case for dual tree
            if self.k == 0 and self._dualTree and triplesEqual(rootTriple, self._dualTree[0].binaryTree.rootValue()):
                processTree(self._dualTree[0], 0)
                processTree(self._dualTree[1], 1)
                return result
            else:
                loc = TripleLocation(self, rootTriple)
                if loc.tree == None:
                    processTriple(rootTriple)
                    return result
                if loc.degenerate:
                    processTree(loc.tree, loc.pathLengthToTerminal - 1)
                else:
                    processNonDegenerateNode(loc.matchingTreeNode)
                return result

        # add all matching singletons
        i = 0
        s = self._nthSingleOrIsolatedTriple(i)
        while s != None and tripleMagnitude(s) <= bound:
            processTriple(s)
            i += 1
            s = self._nthSingleOrIsolatedTriple(i)

        # now all trees
        i = 0
        t = self._nthTree(i)
        while t != None and tripleMagnitude(t.terminalTriple()) <= bound:
            processTree(t, 0)
            i += 1
            t = self._nthTree(i)
        
        # now dual tree, if applicable
        if self._dualTree != None:
            processTree(self._dualTree[0], 0)
            processTree(self._dualTree[1], 1)
        
        result.sort(key=lambda triple: tripleMagnitude(triple))
        return result
    
    # Retrieves the triple at the specified Farey index with respect to a particular root triple.
    # None is returned if p and q don't meet the requirements or rootTriple is not a part of an infinite full binary tree.
    # p, q: Two non-negative relatively prime integers such that 0 < p/q < 1.
    # rootTriple: A triple which is an element of a full infinite binary tree of triples.
    #             This triple will be assigned the Farey triple (0/1, 1/2, 1/1). The Farey tree 
    #             will be superimposed on the k-Markov tree at this location, and the triple occupying 
    #             the spot of the Farey triple (_, p/q, _) will be returned.
    def tripleAtFareyIndex(self, p: int, q: int, rootTriple: Triple) -> Triple | None:
        if not self.isTriple(rootTriple):
            self._printNotATripleError("tripleAtFareyIndex", rootTriple)
            return None
        loc = TripleLocation(self, rootTriple)
        if loc.tree == None:
            self._printTripleMustBeNonDegenerateError("tripleAtFareyIndex", rootTriple)
            return None
        if loc.degenerate:
            self._printTripleMustBeNonDegenerateError("tripleAtFareyIndex", rootTriple)
            return None
        if not TreeNode.checkFareyPQ(p, q):
            self._printFareyPQError("tripleAtFareyIndex", p, q)
            return None
        
        return loc.matchingTreeNode.nodeValueAtFareyIndex(p, q)
    
    # Determines whether a route is well-formed or not.
    @staticmethod
    def _checkRoute(route: list[int]) -> bool:
        if len(route) == 0:
            return False
        for i in route:
            if i < 0:
                return False
        return True
    
    # Retrieves the triple reachable from rootTriple by a series of "left child" or "right child"
    # moves. None is returned if route is malformed or rootTriple is not a part of an infinite full binary tree.
    # route: This is a list [r0, l0, r1, l1, r2, l2, ...] which means start at the root triple, go to the 
    #        right child r0 times, go to the left child l0 times, go to the right child r1 times, etc. until
    #        the list is exhausted. The empty list is not a valid route; use [0].
    # rootTriple: The triple to start at. This must be a triple in an infinite full binary tree.
    def tripleByRoute(self, route: list[int], rootTriple: Triple) -> Triple | None:
        if not self.isTriple(rootTriple):
            self._printNotATripleError("tripleByRoute", rootTriple)
            return None
        loc = TripleLocation(self, rootTriple)
        if loc.tree == None:
            self._printTripleMustBeNonDegenerateError("tripleByRoute", rootTriple)
            return None
        if loc.degenerate:
            self._printTripleMustBeNonDegenerateError("tripleByRoute", rootTriple)
            return None
        if not KMarkov._checkRoute(route):
            self._printRouteFormatError("tripleByRoute", route)
            return None
        
        return loc.matchingTreeNode.nodeValueFromRoute(route)
    
    # Generates a list of all triples starting at rootTriple and proceeding along the route specified.
    # route: This is a list [r0, l0, r1, l1, r2, l2, ...] which means start at the root triple, go to the 
    #        right child r0 times, go to the left child l0 times, go to the right child r1 times, etc. until
    #        the list is exhausted. The empty list is not a valid route; use [0].
    # rootTriple: The triple to start at. This must be a triple in an infinite full binary tree.
    def enumerateTriplesAlongRoute(self, route: list[int], rootTriple: Triple, _fNameOverride: str | None = None) -> list[Triple] | None:
        fName = _fNameOverride if _fNameOverride != None else "enumerateTriplesAlongRoute"
        if not self.isTriple(rootTriple):
            self._printNotATripleError(fName, rootTriple)
            return None
        loc = TripleLocation(self, rootTriple)
        if loc.tree == None:
            self._printTripleMustBeNonDegenerateError(fName, rootTriple)
            return None
        if loc.degenerate:
            self._printTripleMustBeNonDegenerateError(fName, rootTriple)
            return None
        if not KMarkov._checkRoute(route):
            self._printRouteFormatError(fName, route)
            return None
        
        workingNode = loc.matchingTreeNode
        result: list[Triple] = [workingNode.value]
        goingRight = True
        for dist in route:
            for j in range(dist):
                if goingRight:
                    workingNode = workingNode.rightChild()
                else:
                    workingNode = workingNode.leftChild()
                result.append(workingNode.value)
            goingRight = not goingRight
        return result
    
    # Generates a list of triples beginning with rootTriple and proceeding to the triple 
    # at Farey index (p,q) with respect to rootTriple.
    # None is returned if p and q don't meet the requirements or rootTriple is not a part of an infinite full binary tree.
    # p, q: Two non-negative relatively prime integers such that 0 < p/q < 1.
    # rootTriple: The triple to start at. This must be a triple in an infinite full binary tree.
    def enumerateTriplesToFareyIndex(self, p: int, q: int, rootTriple: Triple) -> list[Triple] | None:
        if not TreeNode.checkFareyPQ(p, q):
            self._printFareyPQError("enumerateTriplesToFareyIndex", p, q)
            return None
        return self.enumerateTriplesAlongRoute(TreeNode.fareyIndexToRoute(p, q), rootTriple, "enumerateTriplesToFareyIndex")    
    
    # Computes the Farey index of a triple with respect to the root of its infinite full binary tree.
    # If triple is not a k-Markov triple, or is degenerate, None is returned.
    def tripleToFareyIndex(self, triple: Triple) -> tuple[int, int] | None:
        if not self.isTriple(triple):
            self._printNotATripleError("tripleToFareyIndex", triple)
            return None
        loc = TripleLocation(self, triple)
        if loc.tree == None:
            # this is a singleton or isolated pair
            self._printTripleMustBeNonDegenerateError("tripleToFareyIndex", triple)
            return None
        if loc.degenerate:
            self._printTripleMustBeNonDegenerateError("tripleToFareyIndex", triple)
            return None
        
        return TreeNode.routeToFareyIndex(loc.route)
    
    # Computes the route of a triple with respect to the root of its infinite full binary tree.
    # If triple is not a k-Markov triple, or is degenerate, None is returned.
    def tripleToRoute(self, triple: Triple) -> list[int] | None:
        if not self.isTriple(triple):
            self._printNotATripleError("tripleToRoute", triple)
            return None
        loc = TripleLocation(self, triple)
        if loc.tree == None or loc.degenerate:
            self._printTripleMustBeNonDegenerateError("tripleToRoute", triple)
            return None
        
        return loc.route
    
    # Enumerates the first N singleton or isolated pair triples in ascending order of 
    # magnitude. If there are not N total singleton or isolated pair triples, then 
    # a list of length less than N will be returned.
    # N: The number of triples to enumerate
    # filterFunc: If not None, only triples with filterFunc(triple) == true will be included.
    def enumerateSingletonOrIsolatedTriples(self, N: int, filterFunc: Callable[[Triple], bool] | None = None) -> list[Triple]:
        n = 0
        res: list[Triple] = []
        s = self._nthSingleOrIsolatedTriple(n)
        while len(res) < N and s != None:
            if filterFunc == None or filterFunc(s):
                res.append(s)
            n += 1
            s = self._nthSingleOrIsolatedTriple(n)
        return res
    
    # Enumerates N binary root triples (those which are the roots of full infinite binary trees).
    # The triples are returned in ascending order in magnitude of their respective *terminal* triples.
    # If there are not N total binary root triples, then a list of length less than N will be returned.
    # N: The number of triples to enumerate
    # filterFunc: If not None, only triples with filterFunc(triple) == true will be included.
    def enumerateBinaryRootTriples(self, N: int, filterFunc: Callable[[Triple], bool] | None = None) -> list[Triple]:
        n = 0
        res: list[Triple] = []
        b = self._nthTree(n)
        if self._dualTree != None:
            for t in self._dualTree:
                if len(res) < N and (filterFunc == None or filterFunc(t.binaryTree.rootValue())):
                    res.append(t.binaryTree.rootValue())
        while len(res) < N and b != None:
            if filterFunc == None or filterFunc(b.binaryTree.root.value):
                res.append(b.binaryTree.rootValue())
            n += 1
            b = self._nthTree(n)
        return res 

    # Enumerates N degenerate triples (those that are not equal to or children of binary root triples)
    # which are not singleton or isolated pair triples.
    # The triples are returned in ascending order in magnitude of their respective *terminal* triples.
    # If there are not N total degenerate triples, then a list of length less than N will be returned.
    # N: The number of triples to enumerate
    # filterFunc: If not None, only triples with filterFunc(triple) == true will be included.
    def enumerateDegenerateNonSingleOrIsolatedTriples(self, N: int, filterFunc: Callable[[Triple], bool] | None = None):
        n = 0
        res: list[Triple] = []
        b = self._nthTree(n)
        if self._dualTree != None:
            extraTriples = self._dualTree[0].aboveBinaryRoot[1:] + self._dualTree[1].aboveBinaryRoot
            for triple in extraTriples:
                if len(res) < N and (filterFunc == None or filterFunc(triple)):
                    res.append(triple)
        while len(res) < N and b != None:
            for triple in b.aboveBinaryRoot:
                if filterFunc == None or filterFunc(triple):
                    res.append(triple)
                    if len(res) == N:
                        return res
            n += 1
            b = self._nthTree(n)
        return res
    
    # Generates the route starting at originTriple and ending at destTriple.
    # None is returned if no such route exists.
    def routeBetween(self, originTriple: Triple, destTriple: Triple) -> list[int] | None:
        if not self.isTriple(originTriple):
            self._printNotATripleError("routeBetween", originTriple)
            return None
        if not self.isTriple(destTriple):
            self._printNotATripleError("routeBetween", destTriple)
            return None
        if self.isDegenerate(originTriple):
            return None
        if self.isDegenerate(destTriple):
            return None
        
        # since originTriple and destTriple are unordered, we have to use TripleLocation here!
        originLoc = TripleLocation(self, originTriple)
        destLoc = TripleLocation(self, destTriple)

        if originLoc.tree != destLoc.tree:
            return None
        
        # check if originLoc route is prefix of destLoc route
        if not TripleLocation.routePrefixedBy(destLoc.route, originLoc.route):
            return None
        
        return TripleLocation.routeRemovePrefix(destLoc.route, originLoc.route)
    
    # Gives the triple formed by performing a Vieta jump on the first entry of (a, b, c).
    # Returns the triple (a', b, c).
    def vietaJumpLeft(self, triple: Triple):
        a, b, c = triple
        return (3*b*c - a + self.k*(3*b*c - b - c), b, c)
    # Gives the triple formed by performing a Vieta jump on the middle entry of (a, b, c).
    # Returns the triple (a, b', c).
    def vietaJumpMiddle(self, triple: Triple):
        a, b, c = triple
        return (a, 3*a*c - b + self.k*(3*a*c - a - c), c)
    # Gives the triple formed by performing a Vieta jump on the right entry of (a, b, c).
    # Returns the triple (a, b, c').
    def vietaJumpRight(self, triple: Triple):
        a, b, c = triple
        return (a, b, 3*a*b - c + self.k*(3*a*b - a - b))
    
    # Generates a latex tree of triples for use in the "forest" package.
    # rootTriple: The subtree to generate. May be degenerate.
    # nodeCriteria: Any subtree of a triple with nodeCriteria(triple) == false will not 
    #               be included in the output.
    def generateLaTeXTree(self, rootTriple: Triple, nodeCriteria: Callable[[Triple, int], bool]) -> str:
        tokens: list[str] = ["\\begin{forest}\n"]

        if not self.isTriple(rootTriple):
            self._printNotATripleError("generateLaTeXTree", rootTriple)
            return ""
        
        def processTreeNode(node: TreeNode, startDepth: int):
            nonlocal tokens
            node.depthFirstTraversal(
                lambda value: None, 
                lambda value, depth: nodeCriteria(value, depth + startDepth), # type: ignore
                lambda value: tokens.append("[{" + str(value) + "}"),
                lambda value: tokens.append("]")
            )
        def processTree(tree: KMarkovTree, aboveRootStart: int, startDepth: int):
            nonlocal tokens
            degenerateCount = 0
            for i in range(aboveRootStart, len(tree.aboveBinaryRoot)):
                if not nodeCriteria(tree.aboveBinaryRoot[i], startDepth + degenerateCount):
                    for i in range(degenerateCount):
                        tokens.append("]")
                    return
                tokens.append("[{" + str(tree.aboveBinaryRoot[i]) + "}")
                degenerateCount += 1
            processTreeNode(tree.binaryTree.root, degenerateCount + startDepth)
            for i in range(degenerateCount):
                tokens.append("]")

        if self.k == 0 and self._dualTree != None and triplesEqual(rootTriple, (-1,-1,1)):
            # special case for dual tree
            tokens.append("[{(-1, -1, 1)}")
            processTree(self._dualTree[0], 1, 1)
            processTree(self._dualTree[1], 1, 1)
            tokens.append("]")
        else:
            loc = TripleLocation(self, rootTriple)
            if loc.tree == None:
                # this is a singleton, add a single node
                tokens.append("[{" + str(rootTriple) + "}]\n")
            else:
                # add any degenerates before we get to the main tree
                if loc.degenerate:
                    processTree(loc.tree, loc.pathLengthToTerminal - 1, 0)
                else:
                    processTreeNode(loc.matchingTreeNode, 0)

        tokens.append("\n\\end{forest}")

        return "".join(tokens)
