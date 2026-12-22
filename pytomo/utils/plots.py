"""Reusable plotting formatters, normalization, color scales, and export helpers."""

import json
import os
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import numpy.ma as ma
import matplotlib
from matplotlib import colors
from matplotlib.colors import Normalize
from matplotlib.ticker import FormatStrFormatter
from PIL import Image


class LogFormatterTeXExponent(FormatStrFormatter, object):
    """Extends pylab.LogFormatter to use 
    tex notation for tick labels."""
    
    def __init__(self, *args, **kwargs):
        super(LogFormatterTeXExponent, 
              self).__init__(*args, **kwargs)
        
    def __call__(self, *args, **kwargs):
        """Wrap call to parent class with 
        change to tex notation."""
        label = super(LogFormatterTeXExponent, 
                      self).__call__(*args, **kwargs)
        
        import re
        label = label.replace('--','-')
        x = float(label)
        label = '%.3g'%x

     
        if 'e' in label:
            if label[:2] == '1e':
                label_ = '10^{%d}'%int(label[2:])
            else:
                label_ = re.sub(r'e(\S)0?(\d+)',r'\\cdot 10^{\1\2}',str(label))
            label_.replace('.',r'\!.\!')

            label_ = "$" + label_ + "$"
            label_ = label_.replace('+','')
            #print label_
        else:
            label_ = '$%g$'%x

        return label_

class symlogNorm(Normalize):    
    def __init__(self,linthresh,vmin=None,vmax=None,clip=False):
        Normalize.__init__(self,vmin,vmax,clip)
        self.linthresh=float(linthresh)
        self.vmax=float(vmax)
        self.vmin=float(vmin)


    def __call__(self, value, clip=None):
        if clip is None:
            clip = self.clip

        result, is_scalar = self.process_value(value)

        self.autoscale_None(result)
        vmin, vmax = self.vmin, self.vmax          
        if vmin == vmax:
            result.fill(0) # Or should it be all masked? Or 0.5?
        else:
            vmin = float(vmin)
            vmax = float(vmax)
            if clip:
                mask = ma.getmask(result)
                result = ma.array(np.clip(result.filled(vmax), vmin, vmax),
                                  mask=mask)
            # ma division is very slow; we can take a shortcut
            resdat = result.data;   resdat/=self.linthresh
            resdat = np.arcsinh(resdat,out=resdat)
            vmin = np.arcsinh(vmin/self.linthresh)
            vmax = np.arcsinh(vmax/self.linthresh)
            resdat-= vmin
            resdat/= vmax-vmin
  
            result = ma.array(resdat, mask=result.mask, copy=False)

        if is_scalar:
            result = result[0]

        return result

    def inverse(self, value):
        if not self.scaled():
            raise ValueError("Not invertible until scaled")
        vmin, vmax = self.vmin, self.vmax
        vmin = np.arcsinh(vmin/self.linthresh)
        vmax = np.arcsinh(vmax/self.linthresh)
        val = np.asarray(value)
        try:
            val*=(vmax-vmin);  val+= vmin
            val = np.sinh(val,out= val)
            val*= self.linthresh
            return ma.asarray(val)
        except:
            print('problem!')
            return val

def save_slice_fast(data, path, tokamak):
    t = time.time()
    os.makedirs(path, exist_ok=True)

    max_val = data.max()
    normalized = np.clip(data / max_val, 0, 1)

    colormap = matplotlib.colormaps['inferno']
    colored = (colormap(normalized) * 255).astype(np.uint8)  # H x W x slices x 4

    # make zero values transparent
    alpha = colored[..., 3]
    alpha[data == 0] = 0
    colored[..., 3] = alpha

    def save_single(i):
        Image.fromarray(colored[::-1, :, i, :], mode="RGBA").save(f'{path}/tomo_{i:05d}.png')

    with ThreadPoolExecutor() as executor:
        executor.map(save_single, range(data.shape[-1]))

    grid = {
        "x0": tokamak.xgrid[0],
        "y0": tokamak.ygrid[0],
        "x1": tokamak.xgrid[-1],
        "y1": tokamak.ygrid[-1],
        "time": tokamak.tvec
    }

    with open(path + "/grid.json", "w") as f:
        json.dump(grid, f, indent=2)

    print(f'Plotted {data.shape[-1]} reconstructions in {time.time()-t}s')

cdict = {
'red': ((0, 0.1, 0.1),(0.04, 0.15, 0.15),(0.07, 0.25, 0.25), (0.12, 0.4, 0.4),\
    (0.2, 0.6, 0.6),(0.35, 0.9, 0.9),(0.4, 0.9, 0.9),(0.6, 1, 1),(0.8, 1, 1),(0.9, 1, 1),(1, 1, 1)),
'green': ((0, 0.1, 0.1),(0.04, 0.15, 0.15),(0.07, 0.2, 0.2), (0.12, 0.15,0.15 ),\
    (0.2, 0.1, 0.1),(0.35, 0.1, 0.1),(0.4, 0.1, 0.1),(0.6, 0.6, 0.6),(0.8, 1, 1),(0.9, 1, 1),(1, 1, 1)),
'blue' : ((0, 0.3, 0.3),(0.04, 0.5, 0.5),(0.07, 0.6, 0.6), (0.12, 0.6,0.6),\
    (0.2, 0.6, 0.6),(0.35, 0.6, 0.6),(0.4, 0.1, 0.1), (0.6, 0, 0),(0.8, 0, 0),(0.9, 0.8, 0.8),(1, 1, 1))
}

my_cmap_ = colors.LinearSegmentedColormap('my_colormap', cdict, 1024)

my_cmap = my_cmap_
