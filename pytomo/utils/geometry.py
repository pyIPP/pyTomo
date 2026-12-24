"""Geometry helpers: convex hulls, ellipse fits and tangential flux coordinates."""

import numpy as np
from pytomo.utils.math import min_fine
from numpy import linalg
from scipy.interpolate import LinearNDInterpolator


def inside_convex_hull(boundary,x):
    """x.shape = (...,2), boundary.shape = (:,2), boundary must have the clock wise direction
    it is !!not!! working for nonconvex boundaries"""
    def cross(o, a, b): 
        return (a[:,0] - o[:,0]) * (b[...,1,None] - o[:,1]) - (a[:,1] - o[:,1]) * (b[...,0,None] - o[:,0])
    inlayers = np.all(cross(boundary[:-1,:], boundary[1:,:],x) > 0,axis=-1)
    return inlayers


class fitEllipse:
    def __init__(self,x,y):
        x = x[:,np.newaxis]
        y = y[:,np.newaxis]
        D =  np.hstack((x*x, x*y, y*y, x, y, np.ones_like(x)))
        S = np.dot(D.T,D)
        C = np.zeros([6,6])
        C[0,2] = C[2,0] = 2; C[1,1] = -1

        E, V =  linalg.eig(linalg.solve(S,C))
        self.a = np.real(V[:,3])


    def ellipse_center(self):
        a = self.a
        b,c,d,f,_g,a = a[1]/2, a[2], a[3]/2, a[4]/2, a[5], a[0]
        num = b*b-a*c
        x0=(c*d-b*f)/num
        y0=(a*f-b*d)/num
        return np.array([x0,y0])

    def ellipse_angle_of_rotation(self ):
        a = self.a
        b,c,_d,_f,_g,a = a[1]/2, a[2], a[3]/2, a[4]/2, a[5], a[0]
        return 0.5*np.arctan(2*b/(a-c))

    def ellipse_axis_length( self ):
        a = self.a
        b,c,d,f,g,a = a[1]/2, a[2], a[3]/2, a[4]/2, a[5], a[0]
        up = 2*(a*f*f+c*d*d+g*b*b-2*b*d*f-a*c*g)
        down1=(b*b-a*c)*( (c-a)*np.sqrt(1+4*b*b/((a-c)*(a-c)))-(c+a))
        down2=(b*b-a*c)*( (a-c)*np.sqrt(1+4*b*b/((a-c)*(a-c)))-(c+a))
        res1=np.sqrt(abs(up/down1))
        res2=np.sqrt(abs(up/down2))
        return np.array([res1, res2])


def get_rho_tan(rhop, magx, magy,XC, YC, npoints=100):

    Rc,Zc = magx[:,0].mean(), magy[:,0].mean()

    magx_ext = (magx[:,-1]-Rc)*10+Rc
    magy_ext = (magy[:,-1]-Zc)*10+Zc

    MagXY = np.c_[np.r_[Rc,np.c_[magx,magx_ext].ravel()] ,np.r_[Zc,np.c_[magy,magy_ext].ravel()]].T

        
    rho_mag = np.outer(np.ones(magx.shape[0]),np.r_[rhop,10])

    LNDI = LinearNDInterpolator(MagXY.T, np.r_[0,rho_mag.ravel()],fill_value=10) #14ms            

    imin = np.minimum(np.argmin(np.hypot(XC-Rc, YC-Zc),0), len(XC)-2)
    
    XC1 = XC[imin  , np.arange(len(imin))]
    XC2 = XC[imin+1, np.arange(len(imin))]
    YC1 = YC[imin  , np.arange(len(imin))]
    YC2 = YC[imin+1, np.arange(len(imin))]
    
    
    xmax = magx[:,-1].max()
    xmin = magx[:,-1].min()
    ymax = magy[:,-1].max()
    ymin = magy[:,-1].min()
    x = np.array((xmin,xmax))[:,None]
    y = (YC2-YC1)/(XC2-XC1)*(x-XC1)+YC1
    y = np.minimum(np.maximum(ymin,y ), ymax)
    x = (XC2-XC1)/(YC2-YC1)*(y-YC1)+XC1
    x = (x[0]+x[1])/2+.5*np.linspace(-1,1,npoints)[:,None]*(x[1]-x[0])*np.sign(XC2-XC1)
    y = (YC2-YC1)/(XC2-XC1)*(x-XC1)+YC1
    
    
    rho = LNDI(np.array((x,y)).T)

    cos_theta = np.zeros(len(rho))
    rho_tangent = np.zeros(len(rho))
    Rtan = np.zeros(len(rho))
    Ztan = np.zeros(len(rho))

    irho = np.arange(len(rho.T))
    for ilos,r  in enumerate(rho):
        rhomin,i_min = min_fine(irho,r)
        rho_tangent[ilos] = rhomin
        Rtan[ilos] = np.interp(i_min, np.arange(len(x)),x[:,ilos])
        Ztan[ilos] = np.interp(i_min, np.arange(len(x)),y[:,ilos]) 
        cos_theta[ilos] = (Rtan[ilos]-Rc)*(YC2[ilos]-YC1[ilos])-( XC2[ilos]-XC1[ilos])*(Ztan[ilos]-Zc)


    rho_tangent*=np.sign(cos_theta)


    return rho_tangent, x,y
