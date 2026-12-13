"""Numerical controls for the moving orbit centre and estimates."""
import numpy as np
from orbits import kernel,fly,inputs,a,HOLDS
from course_run import simulate,SPECS


def constant():
    n=111
    start=np.linspace(18.7,19.3,n)
    speed=np.linspace(105,170,n)
    air=np.column_stack((np.zeros(n),speed))
    clock=np.zeros(n)
    z=np.zeros((n,39))
    z[:,6]=speed
    path=np.tile([1.,8.],(n,1))
    luck=np.tile([-1.,1.],(n,1))
    wind=np.array([3.,-15.])
    met=np.tile(wind,(121,20,36,1))
    for bank in [15.,20.,30.]:
        for rotations in [-1,1,3,6]:
            out=np.empty((n,37))
            rc=kernel()(n,1,rotations,2,1/30,np.deg2rad(12),bank,19.5,
                        met,np.zeros(2),wind,z,start,clock,path,air,luck,clock,out)
            assert rc==0
            period=2*np.pi*speed*1852./3600./(9.80665*np.tan(np.deg2rad(bank)))/3600.
            intended=rotations if rotations>0 else np.ceil((19.5-start)/period)
            np.testing.assert_allclose(out[:,35],intended)
            gap=out[:,31]-out[:,30]
            np.testing.assert_allclose(gap,intended*period,atol=1.e-10)
            np.testing.assert_allclose(out[:,32:34],gap[:,None]*wind,atol=1.e-8)
            np.testing.assert_allclose(out[:,:2],out[:,28:30],atol=1.e-9)
    print('duration, drift and forecast identity in constant winds',12*n)


def sample():
    k='ENE18';j=0
    for _,_,f,d,raw in inputs(k,j,30038,0,4000,a.Winds()):
        x=simulate(*f,SPECS['level'])
        y=fly(*f,'gamma','straight')
        err=np.abs(x-y[:,:26]).max()
        print('comparison to previous simulation, max diff',err)
        assert err<1.e-8
        for key in HOLDS:
            x=fly(*f,'gamma',key)
            y=fly(*f,'gamma',key,True)
            use=[0,1,2,4,6,7,8,26,27,28,29,32,33]
            d=abs(x[:,use]-y[:,use]).max(1)
            print('refine',key,len(x),np.percentile(d,[50,95,100]).round(5))
            assert d.max()<.1
        break


if __name__=='__main__':
    constant()
    sample()
