type Triple = tuple[int, int, int]

# determines if triple1 is the same as triple2 without concern for order
def triplesEqual(triple1: Triple, triple2: Triple):
    a,b,c = triple1
    x,y,z = triple2
    if a == x:
        return b == y and c == z or b == z and c == y
    if a == y:
        return b == x and c == z or b == z and c == x
    if a == z:
        return b == x and c == y or b == y and c == x
    return False

def tripleAllOnes(triple: Triple):
    return triple[0] == 1 and triple[1] == 1 and triple[2] == 1

def tripleMagnitude(triple: Triple):
    return max(abs(triple[0]), abs(triple[1]), abs(triple[2]))