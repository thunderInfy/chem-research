from ion import *
def far(R):
    g,G,r=ion(R,0,extra=True)
    o=ion(R,1)[0]
    v=(g-A(1)/2).min(2*o)-2*g
    assert v>0 and r>0
    d=(2*(G-g)/v).sqrt()
    return 2*g+1/A(R)+v.min(1/r)-d/r,r
if __name__=='__main__':
 import sys
 for arg in sys.argv[1:]:
    print(arg,*(v.str(10) for v in far(Q(arg))))
