import MDSplus as mds
import time
import numpy as np
from  scipy import signal  
import matplotlib.pylab as plt 

    
 
narray = 2  # Two UDB arrays
nchan = 8   # 8 channels per array
  
shot = 199225 
shot =  203188 

mds_server = 'atlas.gat.com'

#read chan i C_sens, Sens value
MDSconn = mds.Connection(mds_server )
MDSconn.openTree('bolom', shot) #Open UDB mds tree for reading calibration data

t = time.time()
 
#fast fetch of multiple MDS+ items at once
def fetch_mds(tdi_paths, templates):
    nodes = [t%p  for t in templates for p in tdi_paths]
    data = MDSconn.get('['+','.join(nodes)+']').data()
    return data.reshape((len(templates),-1)+data.shape[1:]) 

nodes = [f'bol_ud{i+1}{j+1:02d}' for i in range(narray) for j in range(nchan)]

mds_nodes = ['\\BOLOM::TOP.UDIV.'+n for n in nodes]
sens, tau, gain = fetch_mds(mds_nodes,  ['%s:sens', '%s:tau', '%s:gain'])

valid_ch = (tau > 0)&(tau < 1)
 
nodes = np.array(nodes)[valid_ch]
sens = sens[valid_ch]
tau = tau[valid_ch]
gain = gain[valid_ch]

ptdata_templates = [f'PTDATA("%s{s}", {shot})' for s in ['a', 'f']]
amp, phase = fetch_mds(nodes, ptdata_templates)

atime = MDSconn.get(f'dim_of(PTDATA("{nodes[0]}a", {shot}))').data()
power = fetch_mds(mds_nodes,  ['%s:power'])[0]

print('fetched')
 

# create power signals
pinorm = np.pi/1.6866e9 #2^29 counts per pi phase change
ampnorm = gain*5.6875e-9 # counts to volts of signal

phase = pinorm*phase
amp = ampnorm[:,None]*amp

cmplx_sig =  2*amp * np.exp(-1j * phase) 

#remove offset
ibase = (atime > -45) & (atime < -5) 
cmplx_sig -= cmplx_sig[:,ibase].mean(1)[:,None]

#remove some initial spike
cmplx_sig[:,atime  <= -45] = 0

#set mean phase to zero
sig_mean = cmplx_sig.mean(1)
cmplx_sig /= (sig_mean / abs(sig_mean))[:,None]


#remove spikes during ELMs. It is coorrelated with spikes in complex domain, but relation is nonlinear
#in the ideal case, imaginary part is just a random noise. 
n_filter = 21 #enought to remove the spikes
bolo_signal = signal.medfilt(cmplx_sig.real, (1,21))
atime /=  1e3 #s

"""
plt.plot(atime, cmplx_sig[5].real,label='real')
plt.plot(atime, bolo_signal[5],label='filtered')
plt.title(nodes[5])
plt.plot(atime, cmplx_sig[5].imag,label='imaginary')
plt.legend()
plt.show()
"""
 
# Perform Wiener filter deconvolution  
def wiener_deconvolution(x, kernel, noise_power):
 
    assert x.shape[-1]%2 == 0, 'len of x must be even!'
    
    # Fourier transforms of noisy signal and kernel
    fx = np.fft.rfft(x,axis=-1)
    H  = np.fft.rfft(kernel,axis=-1)
  
    # Wiener filter
    G = np.conj(H)/(H*np.conj(H)+noise_power)
   
    # Deconvolution using Wiener filter    
    return np.fft.irfft(G*fx,axis=-1)

#convolved kernel
kernel =  np.exp(-atime / tau[:,None])
noise_power = 20
restored_signal = wiener_deconvolution(bolo_signal, kernel, noise_power)

#remove boundary effects
restored_signal[:,atime < 0] = 0

plt.pcolormesh(atime, nodes,  restored_signal, vmin=0,vmax = restored_signal.max()/30)



# Assume the kernel is the same as the original signal (e.g., an impulse response)
for i in range(len(tau)):
    # Perform Wiener deconvolution
    #restored_signal = wiener_deconvolution(bolo_signal[i], kernel, noise_power)
    convolved_signal = np.convolve(restored_signal[i], kernel[i], mode='full')[:len(atime)]
    f,ax = plt.subplots(2, sharex=True)
    ax[0].plot(atime,  convolved_signal.real,label='convolved')
    ax[0].plot(atime, bolo_signal[i],'--',label='filtered')
    ax[0].plot(atime, cmplx_sig.real[i],':',label='raw signal')
    ax[0].legend(loc='best')
    ax[1].plot(atime, restored_signal[i]*1000*gain[i]/sens[i],label='reconstructed')
    ax[1].plot(atime[atime*1e3  > -45], power[i],'--', label='MDS:power')
    ax[1].legend(loc='best')
    ax[1].set_xlim(1.5, 6)
    ax[1].set_ylim(0,None)
    ax[0].set_ylim(0,None)
    


plt.show()
  





