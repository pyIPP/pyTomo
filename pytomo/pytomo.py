#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
This is main program file. It calls all other submodules. This file contains default setting
for tomography and command-line interface. All functions should be fully accesible via the commandline.



    :Usage: `start.py [ options ]  [ action ] [ shot ]`
    :Example:
            >>> start.py -r -d 5 -w 1,2,3  --reconstruct 2721
            >>> start.py -v -r -d 5 -w 1,2,3 -S4 -R 2721
            >>> start.py --verbose --rapid --data_smooth=5 --wrong_dets=1,2,3 --regularization=4 -G 2721

            ``start.py  or start.py [ options ] -G [shot]`` => start GUI
    :Options: ``-[adeiGDhnopPRrsvwxytb]``

            ``[ --help  ] [ --regularization=TYPE ] [ --danis=RATIO    ] [ --data_smooth=NBINS]``

            #``[ --debug ] [ --input=INPUT    ] [ --noboundary ] [ --output=OUTPUT    ] [ --sparallel ]``

            ``[ --nx=XPIX ] [ --ny=YPIX ] [ --rapid ] [ --separated-plots  ] [ --errorscale=SCALE ]``

            ``[ --wrong_dets=LIST ] [ --tmin=TMIN   ] [ --tmax=TMAX ] [ --verbose ] [ --enable_output ]``

            ``[ --postprocessing ]  [ --tokamak=NUM ] [ --rapid_blocks= ] [ --plot_svd ] [ --wavelets ]``

    :Actions:  ``[ --preview  | --reconstruct | --gui | --web ]``

    :Smoothing: 1 - Isotropic minimum fisher information regularization

            2 - Anisotropic minimum fisher information regularization

            3 - Isotropic minimum diffusion regularization

            4 - Anisotropic minimum diffusion regularization
            
            4    Energy 
            
            5    Isotropic MNGR
            
            6    Anisotropic MNGR
            
            7    Anisotropic Imgesson




"""






import argparse
from pytomo import config

import sys,os
import numpy as np
import time
import os.path
import socket
import matplotlib

from shutil import copyfile

np.set_printoptions(precision=4,linewidth=400)

global cfg_file
cfg_file = "tomography"


def loadSetting( Reload = False):
    """ Subroutine to load saved settings from previous run or default settings if no saved settings exist.

    :param str cfg_file+".npz":  Path to saved setting, generated automatically
    :param bool Reload:         If ``True`` reload all values, else try to load if possible

    :var int shot:      Number of recontructed shot / pulse


    :var bool solid_parallel: Use faster parallel solve, but unbreakable and without progressbar in GUI
    :var int nx:        Number of pixels in X axis
    :var int ny:        Number of pixels in Y axis
    :var str diagnostic: Diagnostic name, e.g. ``D3D_SXR``, ``D3D_SXR_fast``, ``D3D_BOLO``,
                        ``AUG_SXR``, ``TCV_XTOMO`` (see ``config.DIAGNOSTICS``; the position in
                        that tuple is the old numeric ``tok_index``, still accepted)

    :var str regularization: ``mfi_iso``, ``mfi_aniso``, ``mdiff_iso``, ``mdiff_aniso``,
                        ``max_entropy``, ``mngr_iso``, ``mngr_aniso``, ``imgesson``
                        (old numeric codes 0-7 in this order are still accepted)

    :var bool boundary:    Allow regularization with boundary => The reconstruction will be zero on the boundary
    :var bool plot_all:  Plot each timeslice separately. It can be slow
    :var str local_path: Basic path of the program, default setting is path of start.py
    :var str input_path: Path were are searched input data/geometry for tokamaks
    :var list wrong_dets: List of wrong detectors that are ignored, starts from 0 !
    :var double tmin:     Beginning of reconstruction
    :var double tmax:     End of reconstruction
    :var int data_smooth:  Use moving average for input data over `n` bins
    :var int data_undersampling:    Use every `n`-th snapshot
    :var double danis:    Ratio of anisotropic matrices, B = sigmoid(-n)*Bperp+sigmoid(n)*Bpar  => The bigger number the more will reconstruction follow the field For MFI is recommended ~ 4
    :var int virt_chord: Number of virtual chords used in geometry matrix
    :var double boundary_prec:    Set the pressure forcing reconstruction to be zero on boundary. Precision of the virtual senzor (boundary) is min(sigma)/X. Recommended value is 50 but if it is too unsmooth use lower
    :var double error_scale: Scale the expected errors, The higher number the smoother reconstruction. Original value is 1
    :var bool enable_output: Create plots in printable quality (pdf)
    :var str output_path: Path were are printable plots saved
    :var str hostName:  Name of computer, default is `!uname -n``, is used to remove default setting if is changed
    :var bool gnuplot:  Gnuplot is faster but the output graphs quality are worse
    :var bool SVD:  Substract first mode of SVD from plotted results
    :var bool Chords:   Plot chords to the final recontruction graphs
    :var int ifishmax: Number of Minimum Fisher loops (outer loops), recommended is 3
    :var array magfield_shift:   Artificial shift of magnetic field
    :var bool postprocessing:   Perform postprocessing -- total emissivity, position of center of emissivity, entropy, smoothness
    :var bool gui:       Start graphical interface
    :var bool reconstruct:  Perform tomographic reconstruction
    :var int solver: Used main solver for tomography, 0 - MFI, 1 - Rapid MFI, 2 - Fast SVD,3 -Faster SVD, 4 - QR, 5 - GEV, 6 - GSVD, 7 - None
    :var int presolver: Used main presolver for separated MFI solver, 0 - None, 1 - Rapid MFI, 2 - Fast SVD, 3 - QR, 4 - GEV, 5 - small resolution
    :var int ratiosolver: Used abel like solver for determination of ratio of dets, 0 - None, 1 - Rapid MFI, 2 - Fast SVD, 3 - Faster SVD, 4 - Faster SVD, 5 - QR, 6 - GEV,  7 - small resolution
    :var bool rem_back: Remove "background" -- the first timeslices of the reconstruction
    :var bool positive_constrain:  force solution to be positive (not compatible with solver 0 and 1)
    """


    program_path = os.path.dirname(os.path.realpath(__file__))
            
    local_path = os.path.expanduser(os.path.join('~','tomography',''))
    if not os.path.exists(local_path):
        os.mkdir(local_path)
    
    #DIII-D IRIS or OMEGA
    #if os.path.exists('/fusion/projects/codes/pytomo'):
     #   import getpass
        #local_path = '/local-scratch/'+getpass.getuser()+'/pytomo/'
    
    if not os.path.exists(os.path.join(local_path,'geometry')):
        os.makedirs(os.path.join(local_path,'geometry'), exist_ok=True)
        
    from multiprocessing import cpu_count
    n_cpu = cpu_count() 
    if not os.path.isfile(local_path+cfg_file+'.cfg'):
        
        if os.path.exists('/fusion/projects/codes/pytomo'):
            tok_name = 'D3D'
            n_cpu = 4
            
        elif os.path.exists('/afs/ipp-garching.mpg.de/'):
            tok_name = 'AUG'
        elif os.path.exists('/p/'):
            tok_name = 'NSTX'
        else:
            tok_name = 'D3D'
            print('Local installation of pyTomo - location is DIII-D?')
        cfg_path = os.path.join(program_path,cfg_file+'_'+tok_name+'.cfg')
        copyfile(cfg_path,os.path.join(local_path,cfg_file+'.cfg'))
        
        print('Config file was copied from '+cfg_path)
    from pytomo.shared_modules import read_config
    print('Load config from: ', local_path+cfg_file+".cfg")
    inputs = read_config(local_path+cfg_file+".cfg")
    config.normalize_options(inputs)  # old numeric codes -> names
 
    inputs['program_path']= program_path
    inputs['local_path']  = local_path
    inputs['output_path'] = os.path.expanduser(os.path.expandvars(os.path.normpath(inputs['output_path'])))+os.sep
    
    inputs['tmp_folder']  = os.path.expanduser(os.path.expandvars(os.path.normpath(inputs['tmp_folder'])))+os.sep
    inputs.setdefault('n_cpu', n_cpu)
    
    config.wrong_dets_pref = inputs['wrong_dets']
    if 'useCache' in inputs:
        config.useCache = inputs['useCache']

    return inputs



help = """
Usage:
        pytomo [ options ]  [ action ] [ shot ]
        Example:
        pytomo  -d 5 -w 1,2,3  --reconstruct=1 30579
        pytomo -v  -d 5 -w 1:5  -S 4 -R 1 -G  30579
        pytomo --verbose  --data_smooth=5 --wrong_dets=1,2,3,4 --regularization=0 -G 30579
        pytomo  or pytomo [ options ] -G [shot] => start GUI
Options: -[adeiGDhnopPRrsvwxytb]
          [ --help  ] [ --regularization=TYPE ] [ --danis=RATIO    ] [ --data_smooth=NBINS]
          [ --debug ] [ --input=INPUT    ] [ --noboundary ] [ --output=OUTPUT    ] [ --sparallel ]
          [ --nx=XPIX ] [ --ny=YPIX ] [ --rapid ] [ --separated-plots  ] [ --errorscale=SCALE ]
          [ --wrong_dets=LIST ] [ --tmin=TMIN   ] [ --tmax=TMAX ] [ --verbose ] [ --enable_output ]
          [ --postprocessing ]  [ --tokamak=NUM ] [ --rapid_blocks= ] [ --SVD ] [--plot_poloidal_spectrum]
Actions:  [ --preview  | --reconstruct | --gui | --web ]

Regularzation:         0 - Isotropic minimum fisher information regularization
                1 - Anisotropic minimum fisher information regularization
                2 - Isotropic minimum diffusion regularization
                3 - Anisotropic minimum diffusion regularization

If an option is not defined, program will use inputs from previous run or default options.
For more information read the source code or contact me at tomas.odstrcil@ipp.mpg.de.
"""

import getopt, sys, os
def usage():

    print(help)
    sys.exit(1)


 
    
class pytomo_class:
    def __init__(self, inputs):
        
  
        self.inputs = loadSetting( )
        self.inputs.update(inputs)

        #should not be needed!?
        for dir in ['tmp_folder', 'output_path']:
            self.inputs[dir] = os.path.expanduser(os.path.expandvars(self.inputs[dir]))
            os.makedirs(dir, exist_ok=True)
   

    def run(self):
        #matplotlib.rcParams['backend'] = 'Qt5Agg'   
        from pytomo.prepare_data import loaddata
        tok = loaddata(self.inputs, useCache=False, prepare_tokamak = False)
         
        tok.prepare_tokamak()
         
        from pytomo.main import tomography
        inputs, tokamak, progress, output = tomography(self.inputs, tok)

        return  tokamak, output
    
    def fast_plot(self, output, output_path = None):
        from make_graphs import make_graphs
        global inputs
        inputs['fast_plot'] = True
        if output_path is not None:
            inputs['tmp_folder'] = output_path
        
        #it save plots in inputs['tmp_folder']
        make_graphs(output)
 
        

def parse_command_line(inputs, argv=None):
    """Update `inputs` (from the configuration file) with the command line `argv`.
    Precedence: configuration file < config.DIAGNOSTIC_DEFAULTS < command line."""
    parser = argparse.ArgumentParser(description='Perform tomographic recontruction', 
                                     formatter_class=argparse.RawDescriptionHelpFormatter,  epilog='''
        Example:
        pytomo -t D3D_SXR -d 5 -w 1,2,3 --reconstruct=1 163303
        pytomo -t D3D_BOLO -G 163303        (bolometer defaults of the former pytomo_bolo.sh)
        pytomo -v -t AUG_SXR -d 5 -w 1:5 -S mfi_iso -R 1 -G 30579
        pytomo or pytomo [ options ] -G [shot] => start GUI

    If an option is not defined, program will use inputs from previous run or default options.
    For more information read the source code or contact me at odstrcilt@fusion.gat.com''')


    parser.add_argument('shot', metavar='PULSE', help='Number of pulse', type=int, default=inputs['shot'])
    parser.add_argument("-v", "--verbose", "--debug", help=" Set up verbose output on command-line",
                        action='store_true', dest='DEBUG')
    parser.add_argument("-o", "--output", dest='output_path', default=inputs['output_path'],
                        type=str,  help="Path were are printable plots saved")
    parser.add_argument('--no_export', action='store_false', dest='export_results', default=True,
                        help="do not copy the reconstruction (Emissivity_*.npz) to the output path")
    parser.add_argument('--enable_output',action='store_true', dest='enable_output',
                        default=inputs['enable_output'], help="Create plots in printable quality (pdf)")
    parser.add_argument("-n", "--noboundary", action='store_const',const=-1,   default=inputs['boundary'],
                        dest='boundary' , help="Do not zero emissivity out of boundary" )
    parser.add_argument("-b", "--boundary",  type=float, default=inputs['boundary'], dest='boundary',
                        help="Boundary regularization (0 = off)" )
    parser.add_argument("-s", "--separated-plots", action='store_true', default=inputs['plot_all'],
                        dest='plot_all', help="Plot each timeslice separately. It can be slow"  )
    parser.add_argument("--solver", default=inputs['solver'],
                        help='linear solver: %s (default %%(default)s)' % ', '.join(config.SOLVERS))
    parser.add_argument("--solver_precision", default=inputs.get('solver_precision', 'float64'),
                        choices=('float64', 'float32'),
                        help='precision of the decomposition and regularization search (default %(default)s)')
    parser.add_argument("--ratiosolver", default=inputs['ratiosolver'],
                        help='solver for the self-calibration of camera ratios: %s' % ', '.join(config.PRESOLVERS))
    parser.add_argument("--presolver", default=inputs['presolver'],
                        help='solver of the initial guess (background removal, rotation tomography): %s'
                        % ', '.join(config.PRESOLVERS))
    parser.add_argument("--lambda_solver", dest='lambda_solver', default=inputs['lambda_solver'] ,
                        type=str, help='Method to find optimal regularization parameter,'+\
                            ' gcv, press, chi2, or any number between 0 and 1 for manual regularization')
    parser.add_argument("--phantom", dest='use_phantom_data', default=inputs['use_phantom_data'] ,
                        type=str, help='Use artificial phantom instead of a real data:'+\
                        ' Asymmetric, Hollow,Gaussian, Hamming,Flat,Peaked ,shepp_logan,Asymmetric_full,snake,mode')
    parser.add_argument("-S", "--regularization", default=inputs['regularization'],
                        help="regularization: %s (default %%(default)s)" % ', '.join(config.REGULARIZATIONS))
    parser.add_argument("-t", "--tokamak", "--diagnostic", dest='diagnostic',
                        default=inputs.get('diagnostic') or inputs['tok_index'],
                        help="diagnostic: %s (supported); legacy: %s; or the old numeric index"
                        % (', '.join(config.SUPPORTED_DIAGNOSTICS),
                           ', '.join(d for d in config.DIAGNOSTICS if d not in config.SUPPORTED_DIAGNOSTICS)))
    parser.add_argument("-B", "--rapid_blocks", type=int, dest='rapid_blocks',
                        default=inputs['rapid_blocks'] , help="number of blocks for rapid methods")
    parser.add_argument("-x", "--nx" , default=inputs['nx'] , type=int, help="Horizontal resolution")
    parser.add_argument( "-y", "--ny",  default=inputs['ny'],  type=int, help="Vertical resolution")
    parser.add_argument("--tmin", default=inputs['tmin'],  type=float, help=" Beginning of reconstruction")
    parser.add_argument("--tmax", default=inputs['tmax'], type=float, help="End of reconstruction" )
    parser.add_argument("-w", "--wrong_dets" ,  nargs='*', default=inputs['wrong_dets'],metavar='WRONG DET',
                        dest='wrong_dets', help="List of wrong detectors that are ignored, starts from 0 !")
    parser.add_argument("-d",  "--data_smooth", default=inputs['data_smooth'],type=float, dest='data_smooth'
                        ,help="Use moving average for input data over `n` bins" )
    parser.add_argument("-R", "--reconstruct" , default=inputs['reconstruct'],  dest='reconstruct',
                        type=int, help='Perform tomographic reconstruction (0/1)' )
    parser.add_argument("-P", "--preview",  default=inputs['show_preview'], dest='show_preview',
                        action='store_true', help="Show preview and quit")
    parser.add_argument("-G", "--gui", default=inputs['gui'], action='store_true' , 
                        help='Start graphical interface')
    parser.add_argument("-D", "--deriv", default=inputs['deriv'], action='store_true' , 
                        help='Plot graph of derivation')
    parser.add_argument("-r","--proj", default=inputs['plot_projection'], action='store_true' , 
                        help='Plot the projection space')
    
    parser.add_argument("-a", "--danis",default=inputs['danis'], type=float, 
                        help="Ratio of anisotropic matrices, B = sigmoid(-n)*Bperp+sigmoid(n)*Bpar "+\
                            " => The bigger number the more will reconstruction follow "+\
                                "the field For MFI is recommended ~ 4"  )
    parser.add_argument("--pedestal", type=float, default=inputs.get('pedestal', 0),
                        help="pedestal-aware regularization: radial position of the pedestal top (0 = off)")
    parser.add_argument("--pedestal_factor", type=float, default=inputs.get('pedestal_factor', 0.03),
                        help="reduction of the radial smoothing in the pedestal (default %(default)s)")
    parser.add_argument("-e", "--errorscale",default=inputs['error_scale'], dest='error_scale',
                        type=float , help=" Scale the expected errors, The higher number"+\
                            " the smoother reconstruction. Original value is 1")
    parser.add_argument("-p", "--sparallel", default=inputs['solid_parallel'], dest='solid_parallel'
                        ,action='store_true', help="Use faster parallel solve, but "+\
                            "unbreakable and without progressbar in GUI" )
    parser.add_argument("--postprocessing", default=inputs['postprocessing'], dest='postprocessing'
                        ,action='store_true', help='Perform postprocessing -- '+\
                            'total emissivity, position of center of emissivity, entropy, smoothness'  )
    parser.add_argument("--asymmetry", default=inputs['asymmetry'], dest='asymmetry',action='store_true',
                        help='Compute asymmetries of the SXR profile '  )
    parser.add_argument("--plot_svd",action='store_true' , default=inputs['plot_svd'] ,
                        help='Substract first mode of SVD from plotted results')
    parser.add_argument('--plot_poloidal_spectrum', action='store_true' , default=inputs['plot_poloidal_spectrum'],
                        help='Plot a poloidal mode spectrum as function of the radius')
    parser.add_argument('-u', '--undersampling',  dest="data_undersampling",
                        default=inputs['data_undersampling'], help=" Use every `n`-th snapshot" , type=int)
    parser.add_argument( '--sx',  default=0, 
                        help="Shift of magnetic field in X", type=float )
    parser.add_argument( '--sy',  default=0, 
                        help="Shift of magnetic field in Y" , type=float)
    parser.add_argument("--rem_back",  default=inputs['rem_back'], dest='rem_back',
                        action='store_true', help="Remove background from the reconstruction")
    parser.add_argument("--ifishmax", dest='ifishmax', default=inputs['ifishmax'],
                        type=int , help="Maximal number of MFI iterations")
    parser.add_argument( '--transform_order_a', default=inputs['transform_order_a'],type=int,
                        dest='transform_order_a', help="Angular order of transform basic vectors")
    parser.add_argument( '--transform_order_r', default=inputs['transform_order_r'],dest='transform_order_r',
                        help="Radial order of transform basic vectors" , type=int)
    parser.add_argument('-T', '--transform', default=inputs['transform_index'],dest='transform_index',
                        help="""Select orhogonal transformation - 0 - None, 1 - Abel, 2 - Cormack, 
                        3 - Fourier-Bessel""", type=int)
                        #, 4 - zoom, 5- artificial, 6 - in-out asymmetry, 7 - even polynom""" , type=int)
    parser.add_argument('--prune_dets', default=inputs['prune_dets'],dest='prune_dets',
                        help="Use only each n-th detector (for cameras)" , type=int)
    parser.add_argument('--plot_loglin', default=inputs['plot_loglin'],dest='plot_loglin',
                        action='store_true', help="Plot resultes in lin/log scale" )
    parser.add_argument('--sawtooths', default=inputs['sawtooths'],dest='sawtooths',
                        help="Use sawtooth detection algorithm" , action='store_true')
    parser.add_argument('--output_type', default=inputs['output_type'],dest='output_type',
                        help="file type of the plots when output is enable" , type=str)
    parser.add_argument('--positive_constrain', default=inputs['positive_constrain'],action='store_true',
                        dest='positive_constrain', help="force solution to be positive '+\
                        '(not compatible with solver 0 and 1)" )
    parser.add_argument('--impurities', default=inputs['impurities'],action='store_true',
                    dest='impurities', help="Impurity analysis from SXR" )
    
    parser.add_argument( "--dpi" , default=inputs['dpi'] , type=int, help="Resolution of the figures")
    parser.add_argument( "--img_size",  default=inputs['img_size'],  type=int, help="Size of the figures")
    parser.add_argument( "--tmp_folder",  default=inputs['tmp_folder'],  type=str, help="Temporal folder")

    
    
    
    # precedence: configuration file < diagnostic defaults < command line
    args = parser.parse_args(argv)
    try:
        diagnostic = config.option_name(args.diagnostic, config.DIAGNOSTICS, option='diagnostic')
    except ValueError as e:
        parser.error(str(e))
    parser.set_defaults(**config.DIAGNOSTIC_DEFAULTS.get(diagnostic, {}))
    args = parser.parse_args(argv)
    inputs['tok_index'] = None

    for a in vars(args):
        inputs[a] = getattr(args,a)
    try:
        config.normalize_options(inputs)
    except ValueError as e:
        parser.error(str(e))

    return args


def main():
    """
    Main function, process options from command-line and calls other submodules.

    :param:  None
    :raises: None

    """
    #on JET must  be used Qt4Agg backend
    #matplotlib.rcParams['backend'] = 'Agg'  #choose one of GTK GTKAgg GTKCairo CocoaAgg FltkAgg MacOSX QtAgg Qt4Agg TkAgg WX WXAgg Agg Cairo GDK PS PDF SVG
        # !! with no X use Agg !! 


    #try:
    import matplotlib   #on JET must  be used Qt4Agg backend
    try:
        matplotlib.rcParams['backend'] = 'Agg'
        #matplotlib.rcParams['backend'] = 'Qt5Agg'  #choose one of GTK GTKAgg GTKCairo CocoaAgg FltkAgg MacOSX QtAgg Qt4Agg TkAgg WX WXAgg Agg Cairo GDK PS PDF SVG
    except Exception as e:
        print(e)
        ##!! with no X use Agg !! 
        matplotlib.rcParams['backend'] = 'Agg'  #choose one of GTK GTKAgg GTKCairo CocoaAgg FltkAgg MacOSX QtAgg Qt4Agg TkAgg WX WXAgg Agg Cairo GDK PS PDF SVG

    #if matplotlib.compare_versions(matplotlib.__version__, '1.9.9'):
    # http://matplotlib.org/users/dflt_style_changes.html
    params = { 
            'axes.labelsize': 'medium',
            'axes.titlesize': 'medium',
            'xtick.labelsize' :'medium',
            'ytick.labelsize': 'medium',
            'font.size':12,
            'mathtext.fontset': 'cm',
            'mathtext.rm': 'serif',
            'grid.color': 'k',
            'grid.linestyle': ':',
            'grid.linewidth': 0.5,
            'lines.linewidth'   : 1.0,
            'lines.dashed_pattern' : (6, 6),
            'lines.dashdot_pattern' : (3, 5, 1, 5),
            'lines.dotted_pattern' : (1, 3),
            'lines.scale_dashes': False,
            'errorbar.capsize':3,
            'mathtext.fontset': 'cm',
            'mathtext.rm' : 'serif',
            'legend.loc':'upper right',
            'legend.fontsize':'large',
            'legend.framealpha':None,
            'legend.scatterpoints':3,
            'legend.edgecolor':'inherit'}
                
     
      

    matplotlib.rcParams.update(params)

    from pytomo import main
    from pytomo.prepare_data import loaddata
    inputs = loadSetting( )

    inputs['tmp_folder']  = os.path.expanduser(os.path.expandvars(inputs['tmp_folder' ]))
    inputs['output_path'] = os.path.expanduser(os.path.expandvars(inputs['output_path']))

    for f in [inputs['tmp_folder'],inputs['output_path']]:
        os.makedirs(f, exist_ok = True)
            
            
    if len(sys.argv) == 1:
        inputs['solid_parallel'] = False
        inputs['prune_dets'] = 0
        tok = loaddata(inputs)
        startGUI(inputs, tok)
        sys.exit(0)
        
    elif  len(sys.argv) == 2 and  sys.argv[1] in ('-v', "--verbose", "--debug"):
        config.DEBUG = True

        inputs['solid_parallel'] = False
        inputs['prune_dets'] = 0
        tok = loaddata(inputs)
        startGUI(inputs, tok)
        sys.exit(0)

    

 
    
  
    # default options !!! 
    deriv = False
    plot_projection = False
    
    if 'dpi' not in inputs: inputs['dpi'] = 85
    if 'img_size' not in inputs: inputs['img_size'] = 6


    args = parse_command_line(inputs)

    if inputs['error_scale'] <= 0: inputs['error_scale'] = 1e-2
 

    config.DEBUG = inputs['DEBUG']
    
    if args.DEBUG:
        rapid_blocks = 1
        
        
    args.dpi = int(float(os.environ.get('QT_SCALE_FACTOR',1))*args.dpi)


    wrong_dets =  inputs['wrong_dets']
    if wrong_dets != [] and isinstance(wrong_dets[0],str):
        from pytomo.shared_modules import parse_index_list
        wrong_dets = parse_index_list(','.join(wrong_dets)) - 1
 
    config.wrong_dets_pref = np.hstack(( config.wrong_dets_pref , wrong_dets))
    #config.wrong_dets_defined = wrong_dets
    #print('config.wrong_dets_defined', config.wrong_dets_defined)

    config.magfield_shift = args.sx,args.sy
  
    assert args.tmin <= args.tmax, "tmin is greater than tmax " + str(args.tmin) + '  ' + str(args.tmax)

    tok = loaddata(inputs)

    if not inputs['gui'] or inputs['reconstruct']:
        tok.prepare_tokamak()
 
    if inputs['show_preview']:
        from pytomo.gui import qt as qt  # noqa: F401  selects the Qt binding for matplotlib
        import matplotlib.pyplot as plt
        from pytomo.prepare_data import preview
        plt.switch_backend('QtAgg')
        preview(plt.gcf(),inputs, tok,True, True)
        plt.show()
        sys.exit(0)

    elif inputs['deriv']:
        from pytomo.gui import qt as qt  # noqa: F401
        import matplotlib.pyplot as plt
        from pytomo.core.graph_derivation import graph_derivation
        plt.switch_backend('QtAgg')
        graph_derivation(4, tok)
        plt.show()
        sys.exit(0)
        
    elif inputs['proj']:
        from pytomo.core.geom_mat_setting import loadgeometry, plot_projection_space
        
        xchords, ychords, distance, nl,virt_chord  = loadgeometry(tok.geometry_path, list(tok.detectors_dict.keys()),100)   
        plot_projection_space(tok,xchords, ychords, virt_chord,nl)
        sys.exit(0)
        
    elif inputs['gui']:
        startGUI(inputs, tok)
        
    elif inputs['reconstruct'] or inputs['ntm']:
        startCUI(inputs, tok)

    print("""\n\n\nPlease, acknowledge this tomographic code by citing these papers: 
    
    Odstrcil, T., et al. "Optimized tomography methods for plasma 
        emissivity reconstruction at the ASDEX  Upgrade tokamak.
        " Review of Scientific Instruments 87.12 (2016): 123505.
    
    Odstrcil, M., et al. "Modern numerical methods for plasma 
        tomography optimisation."  Nuclear Instruments and Methods 
        in Physics Research Section A: Accelerators, Spectrometers,
        Detectors and Associated Equipment 686 (2012): 156-161.

    Thank you. 
    """)


def startGUI(inputs, tok):
    """   Start graphical interface: load data for choosen tokamak and open GUI.  In case of errors, try to load commandline interface

    :param inputs dict:  dictionary with all setting generated by `main` and `loadSetting`
    :raises ImportError: missing basic dependencies
    """



    try:
        from pytomo.gui import main_window as GUI
    except ImportError as details:
        print('PyQt6 (or PyQt5) is not available: %s\nFallback to noGUI version' % details)
        tok.prepare_tokamak()
        startCUI(inputs, tok)
        return
    try:
        GUI.main(inputs, tok)
    except:
        print("Loading GUI failed, try to remove cache (`cfg_file`.npz)")
        raise


def startCUI(inputs, tok):
    """
    Start command line user interface, load data for choosen tokamak and perform tomographic reconstruction.

    :param inputs dict:  dictionary with all setting generated by `main` and `loadSetting`
    """

    
    tmp_folder   = os.path.expanduser(os.path.expandvars(inputs['tmp_folder']))
    output_path  = os.path.expanduser(os.path.expandvars(inputs['output_path']))

    if not os.path.isdir( tmp_folder):
        os.mkdir(tmp_folder)
        
    if not os.path.isdir( output_path):
        os.mkdir(output_path)

    from pytomo.main import tomography

    inputs['postprocessing'] |= inputs['impurities']
    
    if inputs['reconstruct']:
        
        print('Reconstruction of shot '+str(inputs['shot'])+' started')
        output = tomography(inputs, tok)
        from pytomo.make_graphs import make_graphs

        make_graphs(output)

        if inputs['plot_svd']:
            make_graphs(output,True)
                        
        if inputs['postprocessing'] and inputs['tsteps']>1:
            from pytomo.make_graphs import postprocessing_plot
            postprocessing_plot(output)
            
        if inputs['plot_poloidal_spectrum'] and inputs['tsteps']>1:
            from pytomo.make_graphs import CalcPoloidalModeSpectrum
            CalcPoloidalModeSpectrum(output)
                        
        if inputs['sawtooths'] and inputs['tsteps']>1:
            from pytomo.analysis.sawtooths import sawtooths_detection
            sawtooths_detection(output)

        if inputs['impurities'] :
            from pytomo.analysis.imp_analysis import imp_analysis
            imp_analysis(output)
        
        if inputs['plot_svd'] :
            from pytomo.make_graphs import make_svd
            make_svd(*output)
        
        if inputs['asymmetry']:
            from pytomo.analysis.asymmetries import EvalAsymmetry
            EvalAsymmetry(  output)

            

            

if __name__ == "__main__":
    main()
