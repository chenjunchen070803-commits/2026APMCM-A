#!/usr/bin/env python3
"""APMCM Q1: reproducible dev-only feature/texture experiment.
Never reads the pre-existing TEST split. RGB+alpha metadata is not a validated spectral band definition.
Output: dev ablation, area diagnostics, optical-appearance stratification, publication figures.
"""
import os, sys, json, time, argparse, shutil
from pathlib import Path
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np, pandas as pd, tifffile, joblib
from scipy.ndimage import uniform_filter, median_filter, sobel
from scipy.stats import spearmanr
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import r2_score
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

ROOT=Path(__file__).resolve().parents[1]
RDIR=ROOT/'results'/'stage6_q1_feature_upgrade';RDIR.mkdir(exist_ok=True,parents=True)
DATAROOT=ROOT.parent
SP=pd.read_csv(ROOT/'results/stage1/spatial_split.csv')
TRAIN=SP[SP.split=='train'].copy().sort_values('id');DEV=SP[SP.split=='validation'].copy().sort_values('id')
NPSEED=20261128
rng=np.random.default_rng(NPSEED)
CAT_NAMES=['optical_dark','optical_green_dominant','optical_bright','optical_other']

plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.linewidth':.7,'savefig.dpi':180,'axes.spines.top':False,'axes.spines.right':False})
C={'ref':'#365f7d','sar':'#a17848','base':'#7f99ad','multi':'#287aa8','opt':'#33a1a1','cooc':'#6a88b6','lee':'#177d74','fp':'#c2574b','fn':'#e3a34a','tp':'#358a78'}

def read(z):
    o=tifffile.imread(DATAROOT/z.optical_path).astype(np.uint8)
    s=tifffile.imread(DATAROOT/z.sar_path).astype(np.uint8)
    y=tifffile.imread(DATAROOT/z.label_path)==1
    return o,s,y

def geo_area(z):
    # WGS84 oblate ellipsoid exact row-integrated area used by prior stage.
    a=6378137.; e=np.sqrt(1-(1-1/298.257223563)**2)
    u=np.sin(np.deg2rad(np.linspace(float(z.north),float(z.south),257)))
    F=u/(2*(1-e*e*u*u))+np.arctanh(e*u)/(2*e)
    return np.broadcast_to((a*a*(1-e*e)*np.deg2rad((z.east-z.west)/256.)*np.abs(np.diff(F))/1e6)[:,None],(256,256))

def intensity(a,window):
    mu=uniform_filter(a,window,mode='reflect'); sd=np.sqrt(np.maximum(uniform_filter(a*a,window,mode='reflect')-mu*mu,0))
    return mu,sd

def make_features(o,s,kind='base'):
    rgb=o[:,:,:3].astype('float32')/255.
    sar=s.astype('float32')/255.
    mean5,sd5=intensity(sar,5); gm5=uniform_filter(rgb.mean(2),5,mode='reflect')
    fs=[rgb[:,:,j] for j in range(3)]+[sar,mean5,sd5,gm5]
    if kind in ('multi','opt','cooc','lee'):
        mu3,sd3=intensity(sar,3); mu7,sd7=intensity(sar,7)
        med3=median_filter(sar,3,mode='reflect')
        grad=np.hypot(sobel(sar,axis=0,mode='reflect'),sobel(sar,axis=1,mode='reflect'))/8.
        fs.extend([mu3,sd3,mu7,sd7,med3,grad])
    if kind in ('opt','cooc','lee'):
        r,g,b=[rgb[:,:,i] for i in range(3)];lum=rgb.mean(2)
        lum7,lumstd7=intensity(lum,7)
        # Relative RGB indices ONLY, not spectral NDWI or NDVI
        nd_green_red=(g-r)/(g+r+0.05)
        nd_green_blue=(g-b)/(g+b+0.05)
        green_dominance=g-(r+b)/2
        fs.extend([lum7,lumstd7,nd_green_red,nd_green_blue,green_dominance])
    if kind in ('cooc','lee'):
        # Direction-averaged 8-level gray-tone co-occurrence contrast and homogeneity.
        # An exact co-occurrence aggregation for nearest-neighbor pairs at each center pixel.
        q=np.clip((sar*8).astype('int16'),0,7)
        b=np.pad(q,((1,1),(1,1)),mode='reflect')
        shifts=[b[1:-1,2:],b[2:,1:-1],b[2:,2:],b[2:,:-2]]
        d=np.stack([(q-v).astype('float32')**2 for v in shifts]);contrast=np.mean(d,axis=0)/49.
        hom=np.mean(1/(1+d),axis=0)
        for win in (3,7):fs.extend([uniform_filter(contrast,win,mode='reflect'),uniform_filter(hom,win,mode='reflect')])
    if kind=='lee':
        # Lee-*like* adaptive smoother on byte display intensities (not physically calibrated SAR).
        locm,locstd=intensity(sar,5);var=locstd**2
        nv=float(np.percentile(var,25));coef=np.clip((var-nv)/(var+1e-6),0,1)
        adaptive=locm+coef*(sar-locm)
        fs.extend([adaptive,sar-adaptive])
    return np.stack(fs,axis=-1).astype('float32',copy=False)

KINDS=['base','multi','opt','cooc','lee']
FIDS={'base':list(range(7)),'multi':list(range(13)),'opt':list(range(18)),'cooc':list(range(22)),'lee':list(range(24))}
NAMES=['RGB R','RGB G','RGB B','SAR gray','SAR mean5','SAR std5','RGB mean5','SAR mean3','SAR std3','SAR mean7','SAR std7','SAR median3','SAR grad','RGB mean7','RGB std7','RGB G-R normalized','RGB G-B normalized','RGB green-dominance','Cooc contrast3','Cooc homo3','Cooc contrast7','Cooc homo7','SAR adaptive5','SAR minus adaptive']

# Sampling same raster indices for all model variants.
for kind in KINDS:assert len(FIDS[kind])==make_features(np.zeros((8,8,4),'uint8'),np.zeros((8,8),'uint8'),kind).shape[2]

