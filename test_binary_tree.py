from binary_tree import BinaryTree, TreeNode

# generates a selection of routes equivalent to the given route
def genEquivRoutes(route: list[int]) -> list[list[int]]:
    res = []
    res.append(route)
    res.append([0,0] + route)
    res.append([0,0,0,0] + route)
    res.append(route + [0,0])
    if len(route) == 1 and route[0] == 0:
        res.append([])
    if len(route) > 2:
        res.append(route[0:1] + [0, 0] + route[1:])
    for i in range(len(route)):
        if route[i] > 0:
            res.append(route[0:i] + [route[i]-1, 0, 1] + route[i+1:])
    return res

ROUTE_FAREY_MATCHING = [
    [0], (1,2),
    [1], (2,3),
    [0,1], (1,3),
    [2], (3,4),
    [1,1], (3,5),
    [0,1,1], (2,5),
    [0,2], (1,4),
    [3], (4,5),
    [2,1], (5,7),
    [1,1,1], (5,8),
    [1,2], (4,7),
    [0,1,2], (3,7),
    [0,1,1,1], (3,8),
    [0,2,1], (2,7),
    [0,3], (1,5)
]

def test_routeToFareyIndex():
    for i in range(0, len(ROUTE_FAREY_MATCHING), 2):
        route = ROUTE_FAREY_MATCHING[i]
        expIndex = ROUTE_FAREY_MATCHING[i + 1]
        for equiv in genEquivRoutes(route):
            assert TreeNode.routeToFareyIndex(route) == expIndex

def test_fareyIndexToRoute():
    for i in range(0, len(ROUTE_FAREY_MATCHING), 2):
        route = ROUTE_FAREY_MATCHING[i]
        farey = ROUTE_FAREY_MATCHING[i + 1]
        assert TreeNode.fareyIndexToRoute(farey[0], farey[1]) == route

def test_nodeAtFareyIndex():
    # construct the Farey tree
    initTuple = (0,1, 1,2, 1,1)
    tree = BinaryTree(
        initTuple, 
        lambda p: (p[0],p[1], p[0]+p[2],p[1]+p[3], p[2],p[3]), #type: ignore
        lambda p: (p[2],p[3], p[2]+p[4],p[3]+p[5], p[4],p[5])  #type: ignore
    )
    for p in range(1, 20):
        for q in range(1, 20):
            if TreeNode.checkFareyPQ(p, q):
                (_,_, a,b, _,_) = tree.root.nodeValueAtFareyIndex(p, q)
                assert a == p and b == q
    # test subtree
    (_,_, a,b, _,_) = tree.root.rightChild().nodeValueAtFareyIndex(3, 5)
    assert a == 5 and b == 7

def test_nodeFromRoute():
    # construct a route tree
    initRoute = [0, True] # True is "going right"
    tree = BinaryTree(
        initRoute,
        lambda p: p[0:-1] + [1, False] if p[-1] else p[0:-2] + [p[-2] + 1, False],
        lambda p: p[0:-2] + [p[-2] + 1, True] if p[-1] else p[0:-1] + [1, True]
    )
    for p in range(1, 20):
        for q in range(1, 20):
            if TreeNode.checkFareyPQ(p, q):
                route = TreeNode.fareyIndexToRoute(p, q)
                for r in genEquivRoutes(route):
                    assert route == tree.nodeValueFromRoute(r)[0:-1]