from kmarkov.triple_utils import Triple
from kmarkov.binary_tree import BinaryTree

# A k-Markov tree usually has degenerate triples above the strictly binary tree.
# We'd like to store these along with the tree. 
class KMarkovTree:
    # nonSingletonTriplesAboveRoot should be sorted in order that they appear in the tree;
    # i.e. nonSingletonTriplesAboveRoot[0] should generate nonSingletonTriplesAboveRoot[1]
    def __init__(self, nonSingletonTriplesAboveRoot: list[Triple], rootBinaryTree: BinaryTree):
        self.binaryTree = rootBinaryTree
        self.aboveBinaryRoot = nonSingletonTriplesAboveRoot
    
    # The terminal triple is the triple which is incident to exactly one edge.
    # Each KMarkovTree has exactly one terminal triple.
    def terminalTriple(self) -> Triple:
        if len(self.aboveBinaryRoot) > 0:
            return self.aboveBinaryRoot[0]
        return self.binaryTree.root.value