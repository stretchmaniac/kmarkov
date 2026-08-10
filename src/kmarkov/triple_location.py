from __future__ import annotations
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from kmarkov.kmarkov import KMarkov # avoid circular runtime dependency

from kmarkov.triple_utils import Triple, tripleMagnitude, triplesEqual

# This determines the type (singleton, isolated pair, or tree) of the specified triple,
# and if it is a part of a tree, the route to the triple from the root of the binary tree.
class TripleLocation:
    # triple must be a solution to the k-Markov equation
    def __init__(self, parent: KMarkov, triple: Triple):
        self.parent = parent
        triplePath = [triple]
        L, M, R = parent.vietaJumpLeft(triple), parent.vietaJumpMiddle(triple), parent.vietaJumpRight(triple)
        # Find a path back to a terminal node
        while not parent.isTerminal(triple):
            LMax, MMax, RMax = tripleMagnitude(L), tripleMagnitude(M), tripleMagnitude(R)
            if LMax <= MMax and LMax <= RMax:
                triple = L
            elif MMax <= RMax:
                triple = M
            else:
                triple = R
            
            triplePath.append(triple)
            L, M, R = parent.vietaJumpLeft(triple), parent.vietaJumpMiddle(triple), parent.vietaJumpRight(triple)

        triplePath.reverse()

        # None if this is a non-tree tuple
        self.tree = parent._treeFromTerminal(triple, None if len(triplePath) == 1 else triplePath[1])
        # The total number of triples between and including triple and the terminal node
        self.pathLengthToTerminal = len(triplePath)

        if self.tree != None:
            # Find the path to the node from the binary tree root, or mark otherwise
            if len(triplePath) <= len(self.tree.aboveBinaryRoot):
                self.degenerate = True
            else:
                self.degenerate = False
                self.route = [0]
                right = True
                workingRoot = self.tree.binaryTree.root
                i = len(self.tree.aboveBinaryRoot) + 1
                while i < len(triplePath):
                    if triplesEqual(triplePath[i], workingRoot.leftChild().value):
                        right = TripleLocation._routeAppendLeft(self.route, right)
                        workingRoot = workingRoot.leftChild()
                    else:
                        right = TripleLocation._routeAppendRight(self.route, right)
                        workingRoot = workingRoot.rightChild()
                    i += 1
                self.matchingTreeNode = workingRoot

    @staticmethod
    def _routeAppendLeft(route: list[int], goingRight: bool):
        if goingRight:
            route.append(1)
        else:
            route[-1] += 1
        return False
    @staticmethod
    def _routeAppendRight(route: list[int], goingRight: bool):
        if goingRight:
            route[-1] += 1
        else:
            route.append(1)
        return True
    
    # prefix must actually be a prefix of route
    @staticmethod
    def routeRemovePrefix(route: list[int], prefix: list[int]) -> list[int]:
        prefixCount = sum(prefix)
        currentSum = 0
        i = 0
        result = []
        while True:
            if currentSum + route[i] >= prefixCount:
                result = route[i:]
                # by including i, we've over-counted.
                result[0] = (currentSum + route[i] - prefixCount)
                if i % 2 == 1:
                    result = [0] + result
                break
            currentSum += route[i]
            i += 1
        if len(result) >= 2 and result[0] == 0 and result[1] == 0:
            return result[2:]
        return result
    
    @staticmethod
    def routePrefixedBy(route: list[int], prefixTestRoute: list[int]) -> bool:
        if len(prefixTestRoute) == 0:
            return True
        if len(route) == 0:
            return False
        
        routeState = (0, 0, True)
        prefixState = (0, 0, True)
        while True:
            rdist = route[routeState[0]] - routeState[1]
            pdist = prefixTestRoute[prefixState[0]] - prefixState[1]
            if min(rdist, pdist) > 0 and routeState[2] != prefixState[2]:
                return False
            if rdist == pdist:
                routeState = (routeState[0] + 1, 0, not routeState[2])
                prefixState = (prefixState[0] + 1, 0, not prefixState[2])
            elif rdist < pdist:
                routeState = (routeState[0] + 1, 0, not routeState[2])
                prefixState = (prefixState[0], prefixState[1] - rdist, prefixState[2])
            elif pdist < rdist:
                routeState = (routeState[0], routeState[1] - pdist, routeState[2])
                prefixState = (prefixState[0] + 1, 0, not prefixState[2])
            if routeState[0] >= len(route) or prefixState[0] >= len(prefixTestRoute):
                return True