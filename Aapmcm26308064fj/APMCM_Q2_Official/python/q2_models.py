import numpy as np
from scipy.ndimage import uniform_filter,median_filter,sobel
import torch
from torch import nn
from torch.nn import functional as F

def intensity(a, window):
    mu = uniform_filter(a, window, mode='reflect')
    sd = np.sqrt(np.maximum(uniform_filter(a * a, window, mode='reflect') - mu * mu, 0))
    return (mu, sd)

def make_features(o, s, kind='base'):
    rgb = o[:, :, :3].astype('float32') / 255.0
    sar = s.astype('float32') / 255.0
    (mean5, sd5) = intensity(sar, 5)
    gm5 = uniform_filter(rgb.mean(2), 5, mode='reflect')
    fs = [rgb[:, :, j] for j in range(3)] + [sar, mean5, sd5, gm5]
    if kind in ('multi', 'opt', 'cooc', 'lee'):
        (mu3, sd3) = intensity(sar, 3)
        (mu7, sd7) = intensity(sar, 7)
        med3 = median_filter(sar, 3, mode='reflect')
        grad = np.hypot(sobel(sar, axis=0, mode='reflect'), sobel(sar, axis=1, mode='reflect')) / 8.0
        fs.extend([mu3, sd3, mu7, sd7, med3, grad])
    if kind in ('opt', 'cooc', 'lee'):
        (r, g, b) = [rgb[:, :, i] for i in range(3)]
        lum = rgb.mean(2)
        (lum7, lumstd7) = intensity(lum, 7)
        nd_green_red = (g - r) / (g + r + 0.05)
        nd_green_blue = (g - b) / (g + b + 0.05)
        green_dominance = g - (r + b) / 2
        fs.extend([lum7, lumstd7, nd_green_red, nd_green_blue, green_dominance])
    if kind in ('cooc', 'lee'):
        q = np.clip((sar * 8).astype('int16'), 0, 7)
        b = np.pad(q, ((1, 1), (1, 1)), mode='reflect')
        shifts = [b[1:-1, 2:], b[2:, 1:-1], b[2:, 2:], b[2:, :-2]]
        d = np.stack([(q - v).astype('float32') ** 2 for v in shifts])
        contrast = np.mean(d, axis=0) / 49.0
        hom = np.mean(1 / (1 + d), axis=0)
        for win in (3, 7):
            fs.extend([uniform_filter(contrast, win, mode='reflect'), uniform_filter(hom, win, mode='reflect')])
    if kind == 'lee':
        (locm, locstd) = intensity(sar, 5)
        var = locstd ** 2
        nv = float(np.percentile(var, 25))
        coef = np.clip((var - nv) / (var + 1e-06), 0, 1)
        adaptive = locm + coef * (sar - locm)
        fs.extend([adaptive, sar - adaptive])
    return np.stack(fs, axis=-1).astype('float32', copy=False)

class Block(nn.Module):

    def __init__(self, i, o):
        super().__init__()
        self.b = nn.Sequential(nn.Conv2d(i, o, 3, padding=1), nn.GroupNorm(4, o), nn.ReLU(), nn.Conv2d(o, o, 3, padding=1), nn.GroupNorm(4, o), nn.ReLU())

    def forward(self, x):
        return self.b(x)

class UNet(nn.Module):

    def __init__(self):
        super().__init__()
        self.e1 = Block(4, 8)
        self.e2 = Block(8, 16)
        self.b = Block(16, 32)
        self.up2 = nn.ConvTranspose2d(32, 16, 2, 2)
        self.d2 = Block(32, 16)
        self.up1 = nn.ConvTranspose2d(16, 8, 2, 2)
        self.d1 = Block(16, 8)
        self.out = nn.Conv2d(8, 1, 1)

    def forward(self, x):
        a = self.e1(x)
        b = self.e2(F.max_pool2d(a, 2))
        c = self.b(F.max_pool2d(b, 2))
        d = self.d2(torch.cat([self.up2(c), b], 1))
        return self.out(self.d1(torch.cat([self.up1(d), a], 1)))
