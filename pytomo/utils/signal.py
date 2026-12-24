"""Smoothing, moving averages and noise estimation on (channels, time) data."""

import numpy as np
from scipy.ndimage import uniform_filter1d
from scipy.signal import convolve2d


def gauss_kern(size, sizey=None):
    """ Returns a normalized 2D gauss kernel array for convolutions """
    ker = max(int(size),1)
    if not sizey:
        sizey = size
        kery = ker
    else:
        kery =  int(sizey)
        sizey = float(sizey)
    x, y = np.mgrid[-ker:ker+1, -kery:kery+1]
    g = np.exp(-(x**2/float(size) + y**2/float(sizey)))
    return g / g.sum()


def blur_image(im, n, ny=None) :
    """ blurs the image by convolving with a gaussian kernel of typical
        size n. The optional keyword argument ny allows for a different
        size in the y direction.
    """
    g = gauss_kern(n, sizey=ny)
    #improc = fftconvolve(im, g, mode='same') 

    improc = convolve2d(im, g, mode='same', boundary="symm") 
    return improc


def MAD(x):
    return np.mean(abs(x-np.mean(x)))


def _running_mean(sig, n, axis=-1):
    """Mean of the `n` samples around each point, over however many of them exist.

    Near either end the window is truncated and the mean is taken over the samples that
    are inside, so the output is as long as the input. For an even `n` the window leans
    one sample to the right, which is what the cumsum form these functions used to share
    did, and `origin` reproduces.
    """
    origin = -(1 - n % 2)
    total = uniform_filter1d(sig, n, axis=axis, mode='constant', cval=0., origin=origin)
    count = uniform_filter1d(np.ones(sig.shape[axis], dtype=total.dtype), n,
                             mode='constant', cval=0., origin=origin)
    shape = [1]*sig.ndim
    shape[axis] = -1
    total /= count.reshape(shape)
    return total


def MovingAveradge(sig, n,axis=-1):
    """Moving average of `n` samples along `axis`, with the window truncated at the ends.

    `scipy.ndimage.uniform_filter1d` does the summation; the cumsum this used to do lost
    most of the mantissa on a long single-precision record riding on an offset (the
    `# can failure due to rounding errors!!` the old code carried), and it overwrote the
    caller's array, which is why several call sites still pass `np.copy(...)`.
    """
    if n <= 1: return sig
    return _running_mean(sig, int(n), axis)


def noise_std(data, segment=1000):
    """Std of the white noise of every sample of `data` (nt, nch), following its slow changes in time.

    From the median absolute second difference, |d2| ~ N(0, 6 sigma^2), in segments of `segment`
    samples, interpolated between their centres. A smooth signal hardly contributes to the second
    difference, and the median ignores sparse jumps (sawtooth crashes, ELMs), so this measures the
    noise rather than the scatter of the signal: its constant part and the part that grows with the
    signal alike. Channels or segments without any variation get inf.
    """
    data = np.asarray(data)
    if not np.issubdtype(data.dtype, np.floating):  # raw digitizer counts
        data = data.astype(np.single)
    nt, nch = data.shape
    if nt < 5:
        return np.full((nt, nch), np.inf, dtype=np.single)
    d2 = np.abs(np.diff(data, 2, axis=0))
    nseg = max(1, len(d2) // segment)
    seg = len(d2) // nseg
    d2 = d2[:nseg * seg].reshape(nseg, seg, nch)
    med = np.median(d2, axis=1)
    # digitizer steps: most second differences of a quiet signal can be exactly zero
    sigma = np.where(med > 0, med / 0.6745, d2.mean(1) * np.sqrt(np.pi / 2)) / np.sqrt(6)
    sigma[~(sigma > 0)] = np.inf  # also NaN
    if nseg == 1:
        return np.broadcast_to(sigma, (nt, nch)).astype(np.single, copy=True)
    t = np.arange(nt)
    centres = (np.arange(nseg) + 0.5) * seg + 1
    nearest = np.clip((t - 1) // seg, 0, nseg - 1)
    out = np.empty((nt, nch), dtype=np.single)
    for j in range(nch):
        if np.all(np.isfinite(sigma[:, j])):
            out[:, j] = np.interp(t, centres, sigma[:, j])
        else:  # interpolating to an inf segment would give NaN
            out[:, j] = sigma[nearest, j]
    return out


def mean_noise_factor(data, n, block, segment=1000):
    """Noise std of the mean of `n` consecutive samples of `data` (nt, nch), relative to the white
    noise of one sample (noise_std), for every sample.

    The white noise falls as 1/sqrt(n). Low-frequency pickup (50-200 Hz in the DIII-D SXR) does not
    average out over less than `block` samples (choose ~5 ms); noise_std of the means of `block`
    samples sees it above their white noise, sigma^2/block. Both follow slow changes in time.
    A single 60 Hz line is read ~2x too low (second differences suppress it), a 50-150 Hz band
    within 10%. Shots differ: 199099 has no pickup
    before 1.1 s, 175860 has it at ~0.5x the white noise of a 10 kHz sample throughout.
    """
    nt, nch = data.shape
    white = noise_std(data, segment)
    n_blocks = nt // block
    pickup2 = np.zeros((nt, nch), dtype=np.single)  # (pickup / white)^2
    if block >= 2 and n_blocks >= 5:
        means = data[:n_blocks * block].reshape(n_blocks, block, nch).mean(1)
        sigma_block = np.repeat(noise_std(means, max(40, segment // block)), block, axis=0)
        sigma_block = np.r_[sigma_block, np.repeat(sigma_block[-1:], nt - len(sigma_block), axis=0)]
        with np.errstate(invalid='ignore', divide='ignore'):
            pickup2 = np.maximum(0, (sigma_block / white) ** 2 - 1. / block)
    # means longer than `block` start to average the pickup out too
    factor = np.sqrt(1. / n + pickup2 * min(1., block / n))
    factor[~np.isfinite(factor)] = 1  # no noise estimate: the error is inf anyway
    return factor


def MovingAveradgeFast(sig, n,axis=-1):
    """Moving average over full windows only: `n` samples shorter than the input.

    Element i is the mean of samples i+1 .. i+n. Same summation change as
    `MovingAveradge`; this one has no caller left outside the unported JET loader.
    """
    n = int(n)
    sig = sig.swapaxes(axis, -1)
    # keep only the windows that lie entirely inside the record
    out = _running_mean(sig, n, -1)
    lo = (n + 1)//2
    out = out[..., lo:lo + sig.shape[-1] - n]
    return out.swapaxes(-1, axis)


def smooth(x,window_len=11,window='hann',axis=-1):
    """Smooth along `axis` with a window from `scipy.signal.get_window`, or an explicit one.

    The default used to be 'hanning', which SciPy no longer accepts (it is 'hann' now), so
    calling this with its own defaults raised ValueError. Note that nothing in pyTomo calls
    this function at present.
    """
    from scipy import signal 

    if not x.ndim in (1,2):
        raise ValueError("smooth only accepts 1 or 2 dimension arrays.")
    if x.shape[axis] < window_len:
        raise ValueError("Input vector needs to be bigger than window size.")
    if window_len < 3:
        return x
        
    x = np.atleast_2d(x)
    x = np.swapaxes(x, -1, axis)
    if isinstance(window, str) or type(window) is tuple:
        w = signal.get_window(window, window_len)
    else:
        w = np.asarray(window)
        if len(w.shape) != 1:
            raise ValueError('window must be 1-D')
        if  w.shape[0] > x.shape[-1]:
            raise ValueError('window is longer than x.')
        window_len = w.shape[0]
    
    # Extend both ends by reflecting the signal through its end point, then convolve every
    # row in one call; `fftconvolve` takes the axis, so the per-row loop is not needed.
    pad_left = 2*x[:,:1] - x[:,window_len-1::-1]
    pad_right = 2*x[:,-1:] - x[:,-1:-window_len:-1]
    s = np.concatenate((pad_left, x, pad_right), axis=-1)

    y = signal.fftconvolve(s, (w/w.sum())[None], mode='same', axes=-1)
    y = np.asarray(y[:,window_len:-window_len+1], dtype=x.dtype)

    y = np.swapaxes(y, -1, axis)

    return np.squeeze(y)
