"""Independent scalar-loop tensor and simultaneous-threshold regressions."""
from __future__ import annotations
import itertools
import math
import unittest

import numpy as np
from validation.matching.joint_scalar import core
from validation.rge.wilson.joint_threshold_state import joint_scale_from_running, JointScaleBlocked


class ScalarPairReferenceTests(unittest.TestCase):
    def test_integral_limits(self):
        for a,b,mu,want in [(4,4,2,0),(4,0,2,1),(0,4,2,1),(4,4,1,-math.log(4)),
                            (4+1e-9,4-1e-9,2,0),(1,.76,1,1+.76/.24*math.log(.76))]:
            self.assertAlmostEqual(core.b0bar(a,b,mu),want,places=10)
            self.assertAlmostEqual(core.b0bar(b,a,mu),want,places=10)
        for a,b,mu in [(-1,2,1),(0,0,1),(1,1,0),(float("nan"),1,1)]:
            with self.assertRaises(ValueError):
                core.b0bar(a,b,mu)

    def toy(self,n):
        rng=np.random.default_rng(33)
        a=rng.normal(size=(3,3,n,n,6))+1j*rng.normal(size=(3,3,n,n,6))
        a=.25*(a+a.swapaxes(0,1)+a.swapaxes(2,3)+a.swapaxes(0,1).swapaxes(2,3))
        q=rng.normal(size=(n,)*4)
        q=sum(q.transpose(p) for p in itertools.permutations(range(4)))/24
        return a,q

    def test_ordered_pair_partition_original_reference(self):
        """Reproduce the archived fixed-shape HY/XY/YY contraction exactly."""
        c,q=self.toy(12)
        groups={'H':range(4),'X':range(4,8),'Y':range(8,12)}
        actual=core.partition_scalar_pairs(c,q,range(8),groups,scalar_axes=(2,3))
        def block(a,b):
            return np.einsum('abcd,ijcdf->ijabf',q[:8,:8,a,b],c[:,:,a,b,:],optimize=True)
        h,x,y=slice(0,4),slice(4,8),slice(8,12)
        expected={('H','Y'):block(h,y)+block(y,h),('X','Y'):block(x,y)+block(y,x),
                  ('Y','Y'):block(y,y)}
        self.assertEqual(actual.keys(),expected.keys())
        for k in actual:
            np.testing.assert_allclose(actual[k],expected[k],atol=1e-12)
        full=np.einsum('abcd,ijcdf->ijabf',q[:8,:8],c,optimize=True)
        light=np.einsum('abcd,ijcdf->ijabf',q[:8,:8,:8,:8],c[:,:,:8,:8,:],optimize=True)
        np.testing.assert_allclose(sum(actual.values()),full-light,atol=1e-12)

    def test_arbitrary_joint_partition_and_log_identity(self):
        """Both heavy species removed at one common scale, arbitrary sizes."""
        c,q=self.toy(9)
        groups={'H':range(4),'S1':range(4,6),'S2':range(6,9)}
        masses=np.array([0.]*4+[1200.**2]*2+[1500.**2]*3)
        def parts(w=None,source=c):
            return core.partition_scalar_pairs(source,q,range(4),groups,scalar_axes=(2,3),weights=w)
        def threshold(mu, source=c):
            w=np.array([[core.b0bar(a,b,mu) if a+b else 0. for b in masses] for a in masses])
            return -sum(parts(w,source).values())/(2*core.LOOP)
        p=parts()
        self.assertEqual(set(p),{('H','S1'),('H','S2'),('S1','S1'),('S1','S2'),('S2','S2')})
        w=np.array([[core.b0bar(a,b,1300.) if a+b else 0. for b in masses] for a in masses])
        explicit=np.einsum('abcd,ijcdf,cd->ijabf',q[:4,:4],c,w,optimize=True)
        np.testing.assert_allclose(threshold(1300.),-explicit/(2*core.LOOP),atol=1e-13)
        h=1e-4
        np.testing.assert_allclose((threshold(1300*math.exp(h))-threshold(1300*math.exp(-h)))/(2*h),
                                   -sum(p.values())/core.LOOP,rtol=1e-9,atol=1e-11)
        d=threshold(1300.)
        np.testing.assert_allclose(d,d.swapaxes(0,1),atol=1e-13)
        np.testing.assert_allclose(d,d.swapaxes(2,3),atol=1e-13)
        np.testing.assert_array_equal(threshold(1300.,c*0),np.zeros_like(d))

    def test_hard_massless_versus_full_mass(self):
        c,q=self.toy(12)
        groups={'H':range(4),'X':range(4,8),'Y':range(8,12)}
        p=core.partition_scalar_pairs(c,q,range(8),groups,scalar_axes=(2,3))
        my=1200.; mx2=1.03e6
        def delta(x):
            return -(p['H','Y']*core.b0bar(my*my,0,my)
                     +p['X','Y']*core.b0bar(my*my,x,my)
                     +p['Y','Y']*core.b0bar(my*my,my*my,my))/(2*core.LOOP)
        self.assertLess(core.b0bar(my*my,mx2,my),core.b0bar(my*my,0,my))
        self.assertGreater(np.linalg.norm(delta(mx2)-delta(0)),0)

    def test_invalid_partition_and_inputs(self):
        c,q=self.toy(9)
        for groups in ({'H':range(4),'S':range(3,9)}, {'H':range(3),'S':range(3,9)},
                       {'H':range(4),'S':range(4,8)}):
            with self.assertRaises(ValueError):
                core.partition_scalar_pairs(c,q,range(4),groups,scalar_axes=(2,3))
        with self.assertRaises(ValueError):
            core.partition_scalar_pairs(c,q,range(4),{'H':range(4),'S':range(4,9)},
                                         scalar_axes=(2,3),weights=np.ones((3,3)))

    def test_joint_crossing_both_scalars_retained(self):
        lo,hi=math.log(1000),math.log(1e5)
        eig=lambda t: np.array([1200.**2,1500.**2])
        for scheme,want in [('geometric',math.sqrt(1200*1500)),('upper',1500)]:
            out=joint_scale_from_running(lo,hi,eig,scheme=scheme)
            self.assertAlmostEqual(out['matching_scale_gev'],want,places=8)
            self.assertTrue(out['two_scalar_eigenstates_both_retained_in_EFT1_until_matching'])
            self.assertFalse(out['intermediate_single_scalar_EFT2_used'])
        with self.assertRaisesRegex(JointScaleBlocked,'tachyonic'):
            joint_scale_from_running(lo,hi,lambda t: np.array([-1.,1e6]))
        with self.assertRaisesRegex(JointScaleBlocked,'missing or non-unique'):
            joint_scale_from_running(math.log(2000),hi,eig)
        with self.assertRaisesRegex(JointScaleBlocked,'missing or non-unique'):
            joint_scale_from_running(lo,hi,lambda t: np.repeat(np.exp(2*(t+.1*math.sin(3*t))),2))


if __name__=='__main__':
    unittest.main()
