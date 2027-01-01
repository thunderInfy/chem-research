from pod import *
def tails(cuts):
    t=time.time()
    for c in cuts:
        m=model(c,'s180');op=Op(m,0)
        e,x,it=op.solve(tol=2.e-8)
        np.savez('g%d'%c,X=x,z=op.z)
        print(c,len(op.z),m.M,it,e[0],e[3],2*sum(e)-.5*((m.H*m.mult*m.rho)@m.rho),time.time()-t)
tails([125,180,225,280,350,420,550])
