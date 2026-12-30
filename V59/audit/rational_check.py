"""External arithmetic checks for the V59 theory fragment. No optimisation libraries or study inputs."""
import itertools as it
from fractions import Fraction as F
from pathlib import Path
import json
HERE=Path(__file__).resolve().parent


def games():
    # Continuous two-group adversary. All vertices from all pairs of supporting lines
    # using integer Cramer's rule in thirds. Includes degenerate line segments and points.
    # Coordinate bounds, total bounds and L1 bounds can force non-grid vertices.
    normals=((1,0),(-1,0),(0,1),(0,-1),(1,1),(-1,-1),(1,-1),(-1,1))
    pairs=[(i,j) for i,j in it.combinations(range(8),2)
           if normals[i][0]*normals[j][1] != normals[j][0]*normals[i][1]]
    intervals=list(it.combinations_with_replacement([-3,-1,0,1,3],2))
    feasible=point=on_boundary=aggregate=nonlattice=0
    for (l,u),(s,t),(a,b) in it.product(intervals,repeat=3):
        rhs=(u,-l,t,-s,b,-a,3,3)
        vertices=set()
        for i,j in pairs:
            x1,y1=normals[i]
            x2,y2=normals[j]
            den=x1*y2-x2*y1
            x=(rhs[i]*y2-rhs[j]*y1)*(2//den)
            y=(x1*rhs[j]-x2*rhs[i])*(2//den)
            if all(px*x+py*y<=2*r for (px,py),r in zip(normals,rhs)):
                vertices.add((x,y))
        if not vertices:
            continue
        feasible+=1
        point+=len(vertices)==1
        on_boundary+=all(abs(x)+abs(y)==6 for x,y in vertices)
        nonlattice+=any(x%2 or y%2 for x,y in vertices)
        proposed=max(max(l,0)+max(s,0),a-min(u,0)-min(t,0))
        aggregate+=proposed>max(l,0)+max(s,0)
        # Randomized strategies upper bounded by an oracle at an adverse vertex;
        # cut by sign axes for a piecewise linear oracle objective.
        floors=[min(i*x+j*y for x,y in vertices) for i,j in it.product([0,1],repeat=2)]
        candidates=vertices.copy()
        for (i,j),r in zip(normals,rhs):
            for x,y in [(0,2*r*j),(2*r*i,0),(0,0)]:
                if all(px*x+py*y<=2*h for (px,py),h in zip(normals,rhs)):
                    candidates.add((x,y))
        ceiling=min(max(x,0)+max(y,0) for x,y in candidates)
        assert max(floors)==ceiling==2*proposed
    return dict(boxes=len(intervals)**3,feasible=feasible,singleton=point,boundary_only=on_boundary,
                stronger_aggregate=aggregate,vertices_off_grid=nonlattice)


def guide_value():
    # Unequal masses with zero-probability groups. Compare sign/chord arguments
    # against explicit minimization over all eight deterministic signal actions.
    policies=list(it.product([0,1],repeat=3))
    checked=degenerate=ties=0
    for w in it.product(range(5),repeat=3):
        if sum(w)!=4:
            continue
        for scores in it.product(range(-2,3),repeat=3):
            z=[F(x,2) for x in scores]
            weighted=[F(p,4)*m for p,m in zip(w,z)]
            m=sum(weighted)
            value=min(0,m)-min(sum(g*t for g,t in zip(weighted,a)) for a in policies)
            assert 2*value==sum(map(abs,weighted))-abs(m)
            assert (value>0)==(min(weighted)<0<max(weighted))
            variance=sum(F(p,4)*(s-m)**2 for p,s in zip(w,z))
            assert variance>=4*value*(abs(m)+value)
            l=min(z);u=max(z)
            if l<0<u:
                assert (u-l)*value<=min(u*(m-l),-l*(u-m))
            checked+=1
            degenerate+=0 in w
            ties+=m==0
    return dict(laws=checked,zero_mass=degenerate,zero_prior_mean=ties)


def boundary_cases():
    tau=F(1,10**10)
    m=w=-tau/2
    # Raw W is a perfect estimate of M, but the locked dead zone chooses Gene.
    assert w>=-tau and m<0 and abs(m)>abs(m-w)
    assert abs(m)<=abs(m-(w+tau))
    # A loose envelope [-2,2] at mean zero gives an unattainable chord bound.
    assert F(2*2,4)>F(1,2)
    # A binary recommendation can improve a default by switching in all groups
    # while conveying no information beyond that better constant action.
    D=F(1,3)
    assert D>0 and min(D,0)==0
    return dict(dead_zone=True,loose_bounds=True,constant_switch=True)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Do not disable assertions")
    report=dict(intervals=games(),bayes=guide_value(),boundaries=boundary_cases())
    print(json.dumps(report,indent=2))
