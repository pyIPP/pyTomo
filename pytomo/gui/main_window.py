#!/usr/bin/env python
# -*- coding: utf-8 -*-
import numpy as np
from contextlib import contextmanager
import pickle
import sys
import os
import os.path

#scale QT applications for high resolution screens 
qtscale = float(os.environ.get('QT_SCALE_FACTOR',1))


#!/usr/bin/env python
# -*- coding: utf-8 -*-
from pytomo.gui.qt import (QApplication, QCheckBox, QComboBox, QDoubleSpinBox, QFileDialog,
                           QGridLayout, QGroupBox, QHBoxLayout, QLabel, QLineEdit, QMainWindow,
                           QMessageBox, QObject, QPixmap, QProgressBar, QPushButton, QRect,
                           QSizePolicy, QSlider, QSpacerItem, QSpinBox, QStyleFactory, QTabWidget,
                           QThread, QToolButton, QVBoxLayout, QWidget, Qt, Signal, center_on_screen)


sys.path.append('../')
from pytomo.make_graphs import CalcPoloidalModeSpectrum, make_graphs, make_svd, postprocessing_plot, svd_residual
from pytomo.utils.plots import my_cmap_
from pytomo.gui.plots import FigurePanel, ReconstructionView, ScaledImage, save_results
from pytomo import make_graphs as make_graphs_module
from pytomo.analysis.sawtooths import plot_sawtooths, sawtooths_detection
from matplotlib.figure import Figure
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg as FigureCanvas
from matplotlib.backends.backend_qtagg import NavigationToolbar2QT
from pytomo.analysis.imp_analysis import imp_analysis
import traceback
from pytomo.prepare_data import loaddata
from pytomo.main import tomography
from pytomo import pytomo
import time
from pytomo.shared_modules import debug
import gc
from pytomo import config
from matplotlib import rcParams

"""
Graphical user interface for Tomography
subprograms: make_graphs - create output graphs and graphs for GUI
             prepare_data - loads data of from file/internet, prepare them to correct format
             start.py    -  main core program, calls all other
inputs:             tomography.npy - file with saved settings, will be automaticly removed when coputer is changed
Tomáš Odstrčil,(Michal Odstrčil), IPP, 2015
"""




@contextmanager
def busy_cursor():
    QApplication.setOverrideCursor(Qt.CursorShape.WaitCursor)
    try:
        yield
    finally:
        QApplication.restoreOverrideCursor()


def is_anisotropic(regularization):
    """Regularizations that smooth along the magnetic flux surfaces (use the danis parameter)."""
    return regularization in ('mfi_aniso', 'mdiff_aniso', 'mngr_aniso', 'imgesson')


class MainWindow(QMainWindow):
    def __init__(self, setting, tokamak):
        QMainWindow.__init__(self, None)
        


        self.setting = setting
        self.tokamak = tokamak

        self.centralwidget = QWidget(self)
        self.gridLayout = QGridLayout(self.centralwidget)
        self.setWindowTitle('Tomography')

        self.Expand = QSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Expanding)
        self.Fixed  = QSizePolicy(QSizePolicy.Policy.Fixed, QSizePolicy.Policy.Fixed)
 

        self.main_tab = QTabWidget(self)
        self.main_tab.setTabPosition(QTabWidget.TabPosition.West)


        self.gridLayout.addWidget(self.main_tab, 0, 0, 1,2)

        self.tables_dict = {}
        
        # IMAGES IN TABLE !!!
        i_tab = 0
        self.tab_widget_reconstruction = QWidget(self)
        self.main_tab.insertTab(i_tab,self.tab_widget_reconstruction, 'Main')
        self.tables_dict['Main'] = i_tab
        i_tab+=1
        self.tab_widget_reconstruction.setSizePolicy(self.Expand)
        self.verticalLayout_rec = QVBoxLayout(self.tab_widget_reconstruction)
        self.horizontalLayout_rec = QHBoxLayout()
        cmap = setting.get('cmap', 'ingesson')
        self.rec_view = ReconstructionView(self, cmap=my_cmap_ if cmap == 'ingesson' else cmap)
        self.rec_view_toolbar = NavigationToolbar2QT(self.rec_view, self)
        self.verticalLayout_rec.addWidget(self.rec_view_toolbar)
        self.horizontalLayout_rec.addWidget(self.rec_view)
        self.verticalLayout_rec.addLayout(self.horizontalLayout_rec)
        # slider
        self.slider_rec = QSlider(Qt.Orientation.Horizontal)
        self.slider_rec_spin = QSpinBox()
        self.slider_rec.setVisible(False)
        self.slider_rec_spin.setVisible(False)

        self.horizontalLayout_9 = QHBoxLayout()
        self.horizontalLayout_9.addWidget(self.slider_rec)
        self.horizontalLayout_9.addWidget(self.slider_rec_spin)
        self.verticalLayout_rec.addLayout(self.horizontalLayout_9)



        # overview plot
        #TODO only for AUG now!!!
        if os.path.exists('geometry/'+tokamak.name+'/overview_plots/'):
            self.tab_widget_overview = QWidget(self)
            self.main_tab.insertTab(i_tab,self.tab_widget_overview, 'Overview')
            self.main_tab.setTabEnabled(i_tab,True)
            self.tables_dict['Overview'] = i_tab
            i_tab+=1
            self.OverviewPlot = QLabel()
            self.OverviewPlot.setAlignment(Qt.AlignmentFlag.AlignCenter)
            self.change_overview_plots()
            self.horizontalLayout_over = QHBoxLayout()
            self.verticalLayout_over = QVBoxLayout(self.tab_widget_overview)
            self.horizontalLayout_over.addWidget(self.OverviewPlot)
            self.verticalLayout_over.addLayout(self.horizontalLayout_over)


        # SVD
        self.tab_widget_SVD = QWidget(self)
        self.verticalLayout_SVD = QVBoxLayout(self.tab_widget_SVD)
        self.horizontalLayout_SVD = QHBoxLayout()
        self.main_tab.insertTab(i_tab,self.tab_widget_SVD, 'SVD analysis')
        self.main_tab.setTabEnabled(i_tab,False)
        self.tables_dict['SVD'] = i_tab
        i_tab+=1
        
        # slider 0: SVD modes (topos, chronos); otherwise one slice without the first mode
        self.Picture_SVD_1 = FigurePanel()
        self.horizontalLayout_SVD.addWidget(self.Picture_SVD_1)
        cmap_neg = setting.get('cmap_neg', 'seismic')
        self.svd_view = ReconstructionView(self, cmap='seismic' if cmap_neg == 'none' else cmap_neg)
        self.svd_view.setVisible(False)
        self.svd_view_toolbar = NavigationToolbar2QT(self.svd_view, self)
        self.svd_view_toolbar.setVisible(False)
        self.verticalLayout_svd_view = QVBoxLayout()
        self.verticalLayout_svd_view.addWidget(self.svd_view_toolbar)
        self.verticalLayout_svd_view.addWidget(self.svd_view)
        self.horizontalLayout_SVD.addLayout(self.verticalLayout_svd_view)
        self.verticalLayout_SVD.addLayout(self.horizontalLayout_SVD)
        

        # slider
        self.slider_SVD = QSlider(Qt.Orientation.Horizontal)
        self.slider_SVD_spin = QSpinBox()
        self.slider_SVD.setVisible(False)
        self.slider_SVD_spin.setVisible(False)
        self.horizontalLayout_SVD = QHBoxLayout()
        self.horizontalLayout_SVD.addWidget(self.slider_SVD)
        self.horizontalLayout_SVD.addWidget(self.slider_SVD_spin)
        self.verticalLayout_SVD.addLayout(self.horizontalLayout_SVD)



        # position
        self.tab_widget_position= QWidget(self)
        self.gridLayout_position= QGridLayout(self.tab_widget_position)
        self.main_tab.insertTab(i_tab,self.tab_widget_position, 'Position')
        self.main_tab.setTabEnabled(i_tab,False)
        self.tables_dict['Position'] = i_tab
        i_tab+=1

        #postprocess right
        self.Picture_position_1 = FigurePanel()
        self.gridLayout_position.addWidget(self.Picture_position_1, 0, 0)

        #postprocess left
        self.Picture_position_2 = FigurePanel()
        self.gridLayout_position.addWidget(self.Picture_position_2, 0, 1)




        # emissivity
        self.tab_widget_emis= QWidget(self)
        self.gridLayout_emis= QGridLayout(self.tab_widget_emis)
        self.main_tab.insertTab(i_tab,self.tab_widget_emis, 'Emissivity')
        self.main_tab.setTabEnabled(i_tab,False)
        self.tables_dict['Emissivity'] = i_tab
        i_tab+=1


        # left
        self.Picture_emis_1 = FigurePanel()
        self.gridLayout_emis.addWidget(self.Picture_emis_1, 0, 0)

        # right
        self.Picture_emis_2 = FigurePanel()
        self.gridLayout_emis.addWidget(self.Picture_emis_2, 0, 1)




        # advanced
        if setting['post_proces_equi']:
            self.tab_widget_advanced= QWidget(self)
            self.gridLayout_advanced= QGridLayout(self.tab_widget_advanced)
            self.main_tab.insertTab(i_tab,self.tab_widget_advanced, 'Equilibrium')
            self.main_tab.setTabEnabled(i_tab,False)
            self.tables_dict['Equilibrium'] = i_tab
            i_tab+=1


            #advanced left
            self.Picture_advanced_1 = FigurePanel()
            self.gridLayout_advanced.addWidget(self.Picture_advanced_1, 0, 0)

            #advanced right
            self.Picture_advanced_2 = FigurePanel()
            self.gridLayout_advanced.addWidget(self.Picture_advanced_2, 0, 1)






        # Convergence
        self.tab_widget_advanced2= QWidget(self)
        self.gridLayout_advanced2= QGridLayout(self.tab_widget_advanced2)
        self.main_tab.insertTab(i_tab,self.tab_widget_advanced2, 'Convergence')
        self.tables_dict['Convergence'] = i_tab
        self.main_tab.setTabEnabled(i_tab,False)
        i_tab+=1


        #Convergence left
        self.Picture_advanced2_1 = FigurePanel()
        self.gridLayout_advanced2.addWidget(self.Picture_advanced2_1, 0, 0)

        #Convergence right
        self.Picture_advanced2_2 = FigurePanel()
        self.gridLayout_advanced2.addWidget(self.Picture_advanced2_2, 0, 1)



        # Asymmetry        
        
        self.tab_widget_asymmetry= QWidget(self)
        self.verticalLayout_Asymmetry = QVBoxLayout(self.tab_widget_asymmetry)
        self.horizontalLayout_Asymmetry = QHBoxLayout()

        self.main_tab.insertTab(i_tab,self.tab_widget_asymmetry, 'Asymmetry')
        self.main_tab.setTabEnabled(i_tab,False)
        self.tables_dict['Asymmetry'] = i_tab
        i_tab+=1
        
    
        self.Picture_asymmetry = FigurePanel()
        self.horizontalLayout_Asymmetry.addWidget(self.Picture_asymmetry)
        self.verticalLayout_Asymmetry.addLayout(self.horizontalLayout_Asymmetry)

        
        # slider
        self.slider_Asymmetry = QSlider(Qt.Orientation.Horizontal)
        self.slider_Asymmetry_spin = QSpinBox()
        self.slider_Asymmetry.setVisible(False)
        self.slider_Asymmetry_spin.setVisible(False)
        self.horizontalLayout_Asymmetry2 = QHBoxLayout()
        self.horizontalLayout_Asymmetry2.addWidget(self.slider_Asymmetry)
        self.horizontalLayout_Asymmetry2.addWidget(self.slider_Asymmetry_spin)
        self.verticalLayout_Asymmetry.addLayout(self.horizontalLayout_Asymmetry2)

        # sawtooths         
        self.tab_widget_sawtooths= QWidget(self)
        self.verticalLayout_Sawtooths = QVBoxLayout(self.tab_widget_sawtooths)
        self.horizontalLayout_Sawtooths = QHBoxLayout()

        self.main_tab.insertTab(i_tab,self.tab_widget_sawtooths, 'Sawtooths')
        self.main_tab.setTabEnabled(i_tab,False)
        self.tables_dict['Sawtooths'] = i_tab
        i_tab+=1
        
    
        self.saw_canvas = FigureCanvas(Figure((15, 6)))
        self.saw_canvas.setSizePolicy(self.Expand)
        self.horizontalLayout_Sawtooths.addWidget(self.saw_canvas)
        self.verticalLayout_Sawtooths.addLayout(self.horizontalLayout_Sawtooths)
        # detection threshold: re-detects from the cached crash indicator, no recomputation
        saw_row = QHBoxLayout()
        self.saw_threshold = QDoubleSpinBox()
        self.saw_threshold.setRange(0.5, 100)
        self.saw_threshold.setSingleStep(0.5)
        self.saw_slider = QSlider(Qt.Orientation.Horizontal)
        self.saw_slider.setRange(5, 1000)         # threshold x 10
        self.saw_slider.valueChanged.connect(lambda v: self.saw_threshold.setValue(v / 10))
        self.saw_threshold.valueChanged.connect(lambda v: self.saw_slider.setValue(int(round(v * 10))))
        self.saw_threshold.valueChanged.connect(self.changeSawThreshold)
        saw_row.addWidget(QLabel('Detection threshold'))
        saw_row.addWidget(self.saw_slider)
        saw_row.addWidget(self.saw_threshold)
        self.verticalLayout_Sawtooths.addLayout(saw_row)
        self.saw_state = None


        # Impurities         
        self.tab_widget_impur= QWidget(self)
        self.verticalLayout_Impur = QVBoxLayout(self.tab_widget_impur)
        self.horizontalLayout_Impur = QHBoxLayout()

        self.main_tab.insertTab(i_tab,self.tab_widget_impur, 'Impurities')
        self.main_tab.setTabEnabled(i_tab,False)
        self.tables_dict['Impurities'] = i_tab
        i_tab+=1
        
    
        self.Picture_Impur = FigurePanel()
        self.horizontalLayout_Impur.addWidget(self.Picture_Impur)
        self.verticalLayout_Impur.addLayout(self.horizontalLayout_Impur)

        # slider
        self.slider_Impur = QSlider(Qt.Orientation.Horizontal)
        self.slider_Impur_spin = QSpinBox()
        self.slider_Impur.setVisible(False)
        self.slider_Impur_spin.setVisible(False)
        self.horizontalLayout_Impur2 = QHBoxLayout()
        self.horizontalLayout_Impur2.addWidget(self.slider_Impur)
        self.horizontalLayout_Impur2.addWidget(self.slider_Impur_spin)
        self.verticalLayout_Impur.addLayout(self.horizontalLayout_Impur2)



        # Poloidal mode number
        self.tab_widget_polnum = QWidget(self)
        self.verticalLayout_polnum = QVBoxLayout(self.tab_widget_polnum)
        self.horizontalLayout_polnum = QHBoxLayout()
        self.main_tab.insertTab(i_tab,self.tab_widget_polnum, 'Poloidal mode num.')
        self.main_tab.setTabEnabled(i_tab,False)
        self.tables_dict['Poloidal mode'] = i_tab
        i_tab+=1

        #wave right
        self.Picture_polnum_1 = FigurePanel()
        #self.Picture_polnum_1.setText('wave profile left')
        self.horizontalLayout_polnum.addWidget(self.Picture_polnum_1)
        #wave left
        self.verticalLayout_polnum.addLayout(self.horizontalLayout_polnum)
        


        i_tab = 0
        # setting tab
        self.left_tab = QTabWidget(self)
        self.gridLayout.addWidget(self.left_tab, 2, 0,2,1)

        # input list
        self.tab_widget_input = QWidget(self)
        self.gridLayout_input = QGridLayout(self.tab_widget_input)
        self.left_tab.insertTab(i_tab,self.tab_widget_input, 'Input')
        self.tables_dict['Input'] = i_tab
        i_tab+=1


        self.Input_label = QLabel("Source:", self.tab_widget_input)
        self.gridLayout_input.addWidget(self.Input_label, 0, 0)
        self.chooseTokamak = QComboBox(self.tab_widget_input)
        item_list = ['Golem - BOLO',
                        "Golem - Camera",
                        "COMPASS - BOLO", 
                        "COMPASS - SXR", 
                        "COMPASS Camera",
                        "JET - slow SXR",
                        "JET - fast SXR" ,
                        "JET - neutrons", 
                        "JET - BOLO", 
                        "ASDEX SXR",
                        "ASDEX SXR_fast",
                        "ASDEX BOLO", 
                        "ASDEX AXUV", 
                        "Tore Supra - SXR",
                        "ToreSupra Camera",
                        "TCV - XTOMO",
                        "TCV - AXUV",
                        "TCV - BOLO",
                        "TCV - DMPX",
                        "TCV - FIR" ,
                        "TCV - XTEPRO",
                        "DIII-D - SXR",
                        "DIII-D - SXR-fast",
                        "DIII-D - BOLO",
                        "DIII-D - DISRAD",
                        ]
        
        
        for item in item_list: 
            self.chooseTokamak.addItem(item)

        self.gridLayout_input.addWidget(self.chooseTokamak, 0, 1)
        self.Shot_label = QLabel("Shot number", self.tab_widget_input)
        self.gridLayout_input.addWidget(self.Shot_label, 1, 0)

        self.lineEdit_Shot = QLineEdit( self.tab_widget_input)
        self.lineEdit_Shot.setMinimumWidth(72)

        self.horizontalLayout_10 = QHBoxLayout()
        self.horizontalLayout_10.addWidget(self.lineEdit_Shot)
        ##add TMIN / TMAX spinboxes
        self.tmin_spin = QDoubleSpinBox()
        self.tmax_spin = QDoubleSpinBox()
        self.tmin_spin.setDecimals(4)
        self.tmax_spin.setDecimals(4)
        self.tmin_spin.setSingleStep(0.1)
        self.tmax_spin.setSingleStep(0.1)


        t_name = self.tokamak.t_name


        self.labelfrom = QLabel( "   Time interval ["+t_name+"]   from:")
        self.labelTo = QLabel( "to")
        self.horizontalLayout_10.addWidget(self.labelfrom)
        self.horizontalLayout_10.addWidget(self.tmin_spin)
        self.horizontalLayout_10.addWidget(self.labelTo)
        self.horizontalLayout_10.addWidget(self.tmax_spin)


        self.gridLayout_input.addLayout(self.horizontalLayout_10, 1, 1)

        self.DataSettingButton = QPushButton("Data Settings", self.tab_widget_input)
        self.ConfigButton = QPushButton("Configuration...", self.tab_widget_input)
        self.ConfigButton.setToolTip('All settings of the configuration file')
        self.horizontalLayout_settings_buttons = QHBoxLayout()
        self.horizontalLayout_settings_buttons.addWidget(self.DataSettingButton)
        self.horizontalLayout_settings_buttons.addWidget(self.ConfigButton)
        self.gridLayout_input.addLayout(self.horizontalLayout_settings_buttons, 2, 1)




        ##output

        self.tab_widget_output = QWidget(self)
        self.gridLayout_output = QGridLayout(self.tab_widget_output)
        self.left_tab.insertTab(i_tab,self.tab_widget_output, 'Output')
        self.tables_dict['Output'] = i_tab
        i_tab+=1

        self.actual_frame = 0

        self.label_output = QLabel("Output Path",self.tab_widget_output)
        self.gridLayout_output.addWidget(self.label_output, 0, 0)

        self.lineEdit_output = QLineEdit(self.tab_widget_output)
        self.gridLayout_output.addWidget(self.lineEdit_output, 0, 1)

        self.AdressButton_output = QToolButton(self.tab_widget_output)
        self.AdressButton_output.setText( "...")
        self.gridLayout_output.addWidget(self.AdressButton_output, 0, 2)


        self.verticalLayout = QVBoxLayout()

        self.enableOutput = QCheckBox("Publication-quality plots", self.tab_widget_output)
        self.Background = QCheckBox("Remove background", self.tab_widget_output)
        self.loglin = QCheckBox("Plot in loglin scale", self.tab_widget_output)

        self.verticalLayout.addWidget(self.enableOutput)
        self.verticalLayout.addWidget(self.Background)
        self.verticalLayout.addWidget(self.loglin)


        self.gridLayout_output.addLayout(self.verticalLayout, 1, 1)

        # export of the last reconstruction (enabled once results exist)
        self.export_buttons = []
        exports = QHBoxLayout()
        for text, slot in (('Export data...', self.exportData), ('Save PDF...', self.exportPDF),
                           ('Save movie...', self.exportMovie)):
            b = QPushButton(text, self.tab_widget_output)
            b.clicked.connect(slot)
            b.setEnabled(False)
            exports.addWidget(b)
            self.export_buttons.append(b)
        self.gridLayout_output.addLayout(exports, 2, 0, 1, 3)

        ##other

        self.tab_widget_other = QWidget(self)
        self.gridLayout_other = QGridLayout(self.tab_widget_other)
        self.left_tab.insertTab(i_tab,self.tab_widget_other, 'Actions')
        self.tables_dict['Actions'] = i_tab
        i_tab+=1

        self.horizontalLayout_act = QHBoxLayout()

        self.verticalLayout_act1 = QVBoxLayout()
        self.verticalLayout_act2 = QVBoxLayout()

        self.reconstruct_box = QCheckBox("Tomography", self.tab_widget_other)
        self.verticalLayout_act1.addWidget(self.reconstruct_box)
        self.SVD_box = QCheckBox("SVD", self.tab_widget_other)
        self.verticalLayout_act1.addWidget(self.SVD_box)
        self.post_box = QCheckBox("Postprocessing", self.tab_widget_other)
        self.verticalLayout_act1.addWidget(self.post_box)
        self.asym_box = QCheckBox("Asymmetries", self.tab_widget_other)
        self.verticalLayout_act1.addWidget(self.asym_box)
        self.saw_box = QCheckBox("Sawtooths", self.tab_widget_other)
        self.verticalLayout_act1.addWidget(self.saw_box)
        self.polnum_box = QCheckBox("Poloidal mode", self.tab_widget_other)
        self.verticalLayout_act2.addWidget(self.polnum_box)
        self.impur_box = QCheckBox("Impurities", self.tab_widget_other)
        self.verticalLayout_act2.addWidget(self.impur_box)
        
        self.gridLayout_other.addLayout(self.verticalLayout_act1, 1, 1)
        self.gridLayout_other.addLayout(self.verticalLayout_act2, 1, 2)

        ## ratio solvers

        self.verticalLayout_solve = QVBoxLayout()

        self.tab_widget_solve = QWidget(self)
        self.gridLayout_solve = QGridLayout(self.tab_widget_solve)
        self.left_tab.insertTab(i_tab,self.tab_widget_solve, 'Solvers')
        self.tables_dict['Solvers'] = i_tab
        i_tab+=1

        self.horizontalLayout_solver_1 = QHBoxLayout()

        self.ratioSolversLabel = QLabel("Ratio presolvers:")
        self.horizontalLayout_solver_1.addWidget(self.ratioSolversLabel)
        self.chooseRatioSolver = QComboBox(self.tab_widget_solve)
        self.chooseRatioSolver.addItem('None', 'none')
        self.chooseRatioSolver.addItem('Joint (exact, SVD2)', 'joint')
        self.chooseRatioSolver.addItem('SVD2 decomposition', 'svd2')
        self.chooseRatioSolver.addItem('QR decomposition', 'qr')

        #presolves
        self.horizontalLayout_solver_1.addWidget(self.chooseRatioSolver)
        self.verticalLayout_solve.addLayout(self.horizontalLayout_solver_1)

        self.horizontalLayout_solver_3 = QHBoxLayout()
        self.solverLabel = QLabel("Solvers:")
        self.horizontalLayout_solver_3.addWidget(self.solverLabel)
        self.chooseSolver = QComboBox(self.tab_widget_solve)
        self.chooseSolver.addItem('SVD2 decomposition', 'svd2')
        self.chooseSolver.addItem('QR decomposition', 'qr')
        self.chooseSolver.addItem('None (return phantom)', 'phantom')

        self.horizontalLayout_solver_3.addWidget(self.chooseSolver)
        self.verticalLayout_solve.addLayout(self.horizontalLayout_solver_3)
        
        
        #lambda solvers
        self.horizontalLayout_solver_6 = QHBoxLayout()
        self.solverLabel = QLabel("Lambda solvers:")
        self.horizontalLayout_solver_6.addWidget(self.solverLabel)
        self.chooseLamSolver = QComboBox(self.tab_widget_solve)
        self.chooseLamSolver.addItem("GCV")
        self.chooseLamSolver.addItem("PRESS")
        self.chooseLamSolver.addItem("AIC") 
        self.chooseLamSolver.addItem("AICc")    
        self.chooseLamSolver.addItem("BIC")
        self.chooseLamSolver.addItem("CHI2")
        self.chooseLamSolver.addItem("Manual")


        self.horizontalLayout_solver_6.addWidget(self.chooseLamSolver)
        self.verticalLayout_solve.addLayout(self.horizontalLayout_solver_6)
        
        
        
        
        


        self.gridLayout_solve.addLayout(self.verticalLayout_solve, 0, 0)

        self.verticalLayout_solve2 = QVBoxLayout()

        self.spacerItem_s1 = QSpacerItem(40, 20, QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Minimum)

        if self.tokamak.allow_self_calibration and len(self.tokamak.dets_index) <= 5:
            self.horizontalLayout_solver_4 = QHBoxLayout()
            self.Calb1_label = QLabel("Calibration")
            self.horizontalLayout_solver_4.addItem(self.spacerItem_s1)
            self.horizontalLayout_solver_4.addWidget(self.Calb1_label)
            self.Calb_spins = list()
            for i in range(len(self.tokamak.dets_index)):
                self.Calb_spins.append(QDoubleSpinBox())
                self.Calb_spins[i].setRange(0.01,2)
                self.Calb_spins[i].setSingleStep(0.05)
                self.Calb_spins[i].setDecimals(2)
                self.horizontalLayout_solver_4.addWidget(self.Calb_spins[i])
                

            self.verticalLayout_solve2.addLayout(self.horizontalLayout_solver_4)

        self.verticalLayout_solve2.addItem(self.spacerItem_s1)
        self.horizontalLayout_solver_6 = QHBoxLayout()
        self.Rapid_spin = QSpinBox()
        self.Rapid_label = QLabel("Number of blocks")
        self.Rapid_spin.setRange(1,999)  #one rapid solve is much slower then one non rapid
        self.Rapid_spin.setSingleStep(1)
        
        
        
        self.horizontalLayout_solver_6.addItem(self.spacerItem_s1)
        self.horizontalLayout_solver_6.addWidget(self.Rapid_label)
        self.horizontalLayout_solver_6.addWidget(self.Rapid_spin)
        
        self.horizontalLayout_solver_7 = QHBoxLayout()
        
        self.Fisher_spin = QSpinBox()
        self.Fisher_label = QLabel("Max Fisher steps")
        self.Fisher_spin.setRange(1,20)  #one rapid solve is much slower then one non rapid
       
       
        self.horizontalLayout_solver_7.addItem(self.spacerItem_s1)
        self.horizontalLayout_solver_7.addWidget(self.Fisher_label)
        self.horizontalLayout_solver_7.addWidget(self.Fisher_spin)        
        
        
        self.horizontalLayout_solver_8 = QHBoxLayout()
        self.manual_regularization = QDoubleSpinBox()
        self.manual_reg_lab = QLabel("Regularization")
        self.manual_regularization.setRange(0,1)  
        self.manual_regularization.setSingleStep(0.05)
        self.manual_regularization.setEnabled(False)
  
        self.horizontalLayout_solver_8.addItem(self.spacerItem_s1)
        self.horizontalLayout_solver_8.addWidget(self.manual_reg_lab)
        self.horizontalLayout_solver_8.addWidget(self.manual_regularization)



        
        
        self.horizontalLayout_solver_9 = QHBoxLayout()
        self.horizontalLayout_solver_9.setAlignment(Qt.AlignmentFlag.AlignRight)

        self.Positivity = QCheckBox("Positivity",  self.tab_widget_solve)

        self.horizontalLayout_solver_9.addWidget(self.Positivity)
        
        self.mfi_positivity = QDoubleSpinBox()
        self.mfi_positivity_lab = QLabel(" ")
        self.mfi_positivity.setRange(-1,15)  
        self.mfi_positivity.setSingleStep(0.2)
        self.mfi_positivity.setDecimals(1)
  
        self.horizontalLayout_solver_9.addWidget(self.mfi_positivity_lab)
        self.horizontalLayout_solver_9.addWidget(self.mfi_positivity)



        
        self.verticalLayout_solve2.addLayout(self.horizontalLayout_solver_6)
        self.verticalLayout_solve2.addLayout(self.horizontalLayout_solver_7)
        self.verticalLayout_solve2.addLayout(self.horizontalLayout_solver_8)
        self.verticalLayout_solve2.addLayout(self.horizontalLayout_solver_9)

        

        self.gridLayout_solve.addLayout(self.verticalLayout_solve2, 0,1)



        ################### Transformations !! #############################################
        
        self.verticalLayout_transform = QVBoxLayout()

        self.tab_widget_transform = QWidget(self)
        self.gridLayout_transform = QGridLayout(self.tab_widget_transform)
        self.left_tab.insertTab(i_tab,self.tab_widget_transform, 'Transformations')
        self.tables_dict['Transformations'] = i_tab
        i_tab+=1

        
        self.horizontalLayout_solver_5 = QHBoxLayout()

        self.transform_label = QLabel("Orthogonal transformation ")
        self.chooseTransform = QComboBox(self.tab_widget_transform)
        
        self.transformations = ["None","Abel","Cormack","Fourier-Bessel"]#,"Zoom","Artificial","in-out asymm.",'polynom']
        for t in self.transformations:
            self.chooseTransform.addItem(t)

        self.verticalLayout_transform.addWidget(self.transform_label)
        self.verticalLayout_transform.addWidget(self.chooseTransform)



        horizontalLayout = QHBoxLayout()
        
        spacerItem = QSpacerItem(40, 20, QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Minimum)
        horizontalLayout.addItem(spacerItem)

        self.transform_label_r = QLabel("Radial order:")
        self.transform_spin_r = QSpinBox()
        self.transform_spin_r.setRange(1,100)

        horizontalLayout.addWidget(self.transform_label_r)
        horizontalLayout.addWidget(self.transform_spin_r)
        
        self.transform_label_a = QLabel("Angular order:")
        self.transform_spin_a = QSpinBox()
        self.transform_spin_a.setRange(0,10)

        horizontalLayout.addWidget(self.transform_label_a)
        horizontalLayout.addWidget(self.transform_spin_a)
        

        self.verticalLayout_transform.addLayout(horizontalLayout)


        

        horizontalLayout = QHBoxLayout()

        spacerItem = QSpacerItem(40, 20, QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Minimum)
        horizontalLayout.addItem(spacerItem)

        self.divertor_label2 = QLabel("x")


        self.verticalLayout_transform.addLayout(horizontalLayout)


        horizontalLayout = QHBoxLayout()

        spacerItem = QSpacerItem(40, 20, QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Minimum)


       
        self.gridLayout_transform.addLayout(self.verticalLayout_transform, 0, 0, 1,1)

        self.verticalLayout_transform2 = QVBoxLayout()


        horizontalLayout = QHBoxLayout()

        self.verticalLayout_transform2.addLayout(horizontalLayout)

        
        horizontalLayout = QHBoxLayout()
        horizontalLayout.addItem(spacerItem)

        
        self.boundary_width_label = QLabel("Boundary region width: ")
        self.boundary_width_spin = QDoubleSpinBox()
        self.boundary_width_spin.setRange(0,99)
        self.boundary_width_spin.setDecimals(1)
        self.boundary_width_spin.setSingleStep(0.1)
        horizontalLayout.addWidget(self.boundary_width_label)
        horizontalLayout.addWidget(self.boundary_width_spin)

        self.verticalLayout_transform2.addLayout(horizontalLayout)
         
        
        self.gridLayout_transform.addLayout(self.verticalLayout_transform2,0, 1,1,1)

        self.groupBox_4 = QGroupBox()
        self.gridLayout_4 = QGridLayout(self.groupBox_4)

        # Two side-by-side columns of label+value pairs (grid cols 0-1 and 2-3), instead of
        # one tall column with a lot of unused horizontal space next to each small control.
        self.Allowboundary = QCheckBox("Allow boundary", self.groupBox_4)
        self.gridLayout_4.addWidget(self.Allowboundary, 0, 0)

        self.Precision_label = QLabel("Boundary regularization",self.groupBox_4)
        self.gridLayout_4.addWidget(self.Precision_label, 0, 2)
        self.Precision_spin = QDoubleSpinBox(self.groupBox_4)
        self.Precision_spin.setRange(0.0,20.)
        self.Precision_spin.setSingleStep(0.1)
        self.Precision_spin.setDecimals(1)
        self.Precision_spin.setSizePolicy(QSizePolicy.Policy.Fixed, QSizePolicy.Policy.Fixed)
        self.horizontalLayout_3 = QHBoxLayout()
        self.spacerItem4 = QSpacerItem(10, 10, QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Minimum)
        self.horizontalLayout_3.addWidget( self.Precision_spin )
        self.horizontalLayout_3.addItem(self.spacerItem4)
        self.gridLayout_4.addLayout(self.horizontalLayout_3, 0, 3)


        self.Smoothing_label = QLabel("Smoothing",self.groupBox_4)
        self.gridLayout_4.addWidget(self.Smoothing_label, 1, 0)

        self.horizontalLayout_4 = QHBoxLayout()
        self.chooseRegularization = QComboBox(self.groupBox_4)
        for name, label in zip(config.REGULARIZATIONS, config.REGULARIZATION_LABELS):
            self.chooseRegularization.addItem(label, name)
        self.chooseRegularization.setSizePolicy(QSizePolicy.Policy.Fixed, QSizePolicy.Policy.Fixed)
        self.spacerItem_reg = QSpacerItem(10, 10, QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Minimum)
        self.horizontalLayout_4.addWidget(self.chooseRegularization)
        self.horizontalLayout_4.addItem(self.spacerItem_reg)
        self.gridLayout_4.addLayout(self.horizontalLayout_4, 1, 1)

        # Pedestal top, below Boundary regularization in the same (right) column.
        self.Pedestal_label = QLabel("Pedestal top", self.groupBox_4)
        self.gridLayout_4.addWidget(self.Pedestal_label, 1, 2)
        self.Pedestal_spin = QDoubleSpinBox(self.groupBox_4)
        self.Pedestal_spin.setRange(0, 1)
        self.Pedestal_spin.setSingleStep(0.01)
        self.Pedestal_spin.setDecimals(2)
        self.Pedestal_spin.setSpecialValueText('off')
        self.Pedestal_spin.setToolTip('Pedestal-aware regularization: radial position of the pedestal top '
                                      '(radial coordinate of the equilibrium, e.g. 0.93).\n'
                                      'The radial smoothing is weakened between it and the separatrix. 0 = off')
        self.Pedestal_spin.setSizePolicy(QSizePolicy.Policy.Fixed, QSizePolicy.Policy.Fixed)
        self.horizontalLayout_pedestal = QHBoxLayout()
        self.spacerItem_pedestal = QSpacerItem(10, 10, QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Minimum)
        self.horizontalLayout_pedestal.addWidget(self.Pedestal_spin)
        self.horizontalLayout_pedestal.addItem(self.spacerItem_pedestal)
        self.gridLayout_4.addLayout(self.horizontalLayout_pedestal, 1, 3)

        self.Anis_label = QLabel("Anisotropic ratio",self.groupBox_4)
        self.gridLayout_4.addWidget(self.Anis_label, 2, 2)
        self.horizontalLayout_anis = QHBoxLayout()
        self.Anis_spin = QDoubleSpinBox(self.groupBox_4)
        self.Anis_spin.setRange(0,99)
        self.Anis_spin.setSingleStep(0.1)
        self.Anis_spin.setDecimals(1)
        self.Anis_spin.setSizePolicy(QSizePolicy.Policy.Fixed, QSizePolicy.Policy.Fixed)
        self.spacerItem_anis2 = QSpacerItem(10, 10, QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Minimum)
        self.horizontalLayout_anis.addWidget(self.Anis_spin)
        self.horizontalLayout_anis.addItem(self.spacerItem_anis2)
        self.gridLayout_4.addLayout(self.horizontalLayout_anis, 2, 3)

        self.Resolution_label = QLabel("Resolution",self.groupBox_4)
        self.gridLayout_4.addWidget(self.Resolution_label, 2, 0)

        self.nx_spin = QSpinBox( self.groupBox_4)
        self.nx_spin.setRange(10,200)
        self.x_label = QLabel("x",self.groupBox_4)
        self.ny_spin = QSpinBox(self.groupBox_4)
        self.ny_spin.setRange(10,300)
        self.spacerItem3 = QSpacerItem(10, 10, QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Minimum)

        self.horizontalLayout_5 = QHBoxLayout()
        self.horizontalLayout_5.addWidget(self.nx_spin)
        self.horizontalLayout_5.addWidget(self.x_label)
        self.horizontalLayout_5.addWidget(self.ny_spin)
        self.horizontalLayout_5.addItem(self.spacerItem3)

        self.gridLayout_4.addLayout(self.horizontalLayout_5, 2, 1)

        self.gridLayout.addWidget(self.groupBox_4, 2, 1)



        #progress
        self.groupBox_2 = QGroupBox()

        self.gridLayout_5 = QGridLayout(self.groupBox_2)

        self.START_button = QPushButton("START",self.groupBox_2)
        self.gridLayout_5.addWidget(self.START_button, 0, 2)

        self.progressBar = QProgressBar(self.groupBox_2)
        self.gridLayout_5.addWidget(self.progressBar, 0, 0)

        self.gridLayout.addWidget(self.groupBox_2, 3, 1)


        if hasattr(self, 'Calb_spins'):
            for i in range(len(self.tokamak.dets_index)):
                self.Calb_spins[i].setToolTip('Set ratio of detectors.\n!! Can be time dependent!!')
        self.chooseSolver.setToolTip('MFI - solve each timeslice separatly\nMFI rapid - all timeslices together\
            \nfaster but less accurate\nsemianalytical methods \n SVD/QR/GEV/GSVD solver ')
        self.chooseRatioSolver.setToolTip('Find a relative calibration of the cameras minimizing residuum')
        self.chooseLamSolver.setToolTip('Method to find optimal regularization parameter')
        self.chooseTransform.setToolTip('Select orthogonal transformation applied on the solved matrices')
        self.Allowboundary.setToolTip('The reconstruction will be zero outside the boundary')
        self.chooseRegularization.setToolTip('Isotropic (rectangular) smoothing prefers smooth in X and Y direction\nAnisotropic smoothing prefers smooth in magnetic field direction\nMDIFF versions use second derivation instead of first\nif no magnetic data availible, falling back to the isotropic version\nFor anisotropic smoothing is better to use higher resolution >=50')
        self.enableOutput.setToolTip('Make a high quality pdf plots, it is slow!!!')

        self.Background.setToolTip('Try to use the first time slices (first 10%) to remove background')
        self.loglin.setToolTip('Transfor data by arcsinh(x) before plotting')

        self.SVD_box.setToolTip('Substract first mode of SVD')
        self.reconstruct_box.setToolTip('Perform tomographic reconstruction')
        self.post_box.setToolTip('Determine center of mass, emissivity,...')
        self.asym_box.setToolTip('Estimate asymmetry of the SXR profile,...')
        self.saw_box.setToolTip('Analyze sawtooth crashes')
        self.impur_box.setToolTip('Estimate impurity density from the radiation profile,...')

        self.polnum_box.setToolTip('Estimate a poloidal number of the mode from the reconstruction')
        self.lineEdit_Shot.setToolTip('Number of shot, expected format is integer, multiple shots are not supported')
        self.Anis_spin.setToolTip('Ratio of anisotropic matrices, B = sigmoid(-x)*Bperp+sigmoid(x)*Bpar \n=> The smaller number the more will reconstruction follow the field\nFor MFI is recommended 0.2, for MDIFF < 0.1' )
        self.Precision_spin.setToolTip('Set the pressure forcing reconstruction to be zero on boundary.\nPrecision of the virtual senzor (boundary) is min(sigma)/X.\nRecommended value is 5 but if it is too unsmooth use lower')
        self.Rapid_spin.setToolTip('Number of equidistant blocks solved using rapid version.\nBe careful, it can create artefacts on the boundaries of the blocks !!')
        self.Fisher_spin.setToolTip('Minimal number of the steps in the Minimum Fisher regularization algorithm')
        self.manual_regularization.setToolTip('Set regularization by hand 0 - smallest, 1 - largest')
        self.Positivity.setToolTip('Force positivity of the solution')
        self.mfi_positivity.setToolTip('Use nonlinear MFI iterations to force positivity')

        self.chooseTokamak.setToolTip('Choose the data source:\nGolem - shots are loaded from internet (shots: 2687-2726)\nCOMPASS - only simulation (shot 2721)\nTore Supra - data from file (shot 2721)\nJET - orig - data from file (shot 65942)\nJET neutrons - data from file (shot 65942)\nJET new - data from file (shots: 65670, 65944 , 65948, 65949, 65952)\n JET bolo - 82291')


        self.slider_rec.valueChanged.connect(self.changeImage_rec)
        self.slider_rec.valueChanged.connect(self.slider_rec_spin.setValue)
        self.slider_rec_spin.valueChanged.connect(self.slider_rec.setValue)
        self.slider_SVD.valueChanged.connect(self.changeImage_SVD)
        self.slider_SVD.valueChanged.connect(self.slider_SVD_spin.setValue)
        self.slider_SVD_spin.valueChanged.connect( self.slider_SVD.setValue)
        self.slider_Asymmetry.valueChanged.connect( self.changeImage_Asym)
        self.slider_Asymmetry.valueChanged.connect(  self.slider_Asymmetry_spin.setValue)
        self.slider_Asymmetry_spin.valueChanged.connect(   self.slider_Asymmetry.setValue)


        self.slider_Impur.valueChanged.connect(self.changeImage_Impur)
        self.slider_Impur.valueChanged.connect(self.slider_Impur_spin.setValue)
        self.slider_Impur_spin.valueChanged.connect(self.slider_Impur.setValue)


        self.AdressButton_output.clicked.connect( self.showDialogOutput)
        self.DataSettingButton.clicked.connect( self.showSetting)
        self.ConfigButton.clicked.connect(self.showConfig)
        self.START_button.clicked.connect( self.actionStart)
        self.chooseRegularization.currentIndexChanged.connect(self.regularizationChanged)
        self.Allowboundary.stateChanged.connect(self.Precision_label.setEnabled)
        self.Allowboundary.stateChanged.connect(self.Precision_spin.setEnabled)

        self.enableOutput.stateChanged.connect(self.lineEdit_output.setEnabled)
        self.enableOutput.stateChanged.connect(self.AdressButton_output.setEnabled)
        self.enableOutput.stateChanged.connect(self.enableOutputChanged)

        self.SVD_box.stateChanged.connect(self.toggleSVD)
        self.reconstruct_box.stateChanged.connect(self.toggle_reconstruct)
        self.post_box.stateChanged.connect(self.toggle_post)
        self.asym_box.stateChanged.connect(self.toggle_asym)
        self.saw_box.stateChanged.connect(self.toggle_saw)
        self.polnum_box.stateChanged.connect(self.toggle_polnum)
        self.impur_box.stateChanged.connect(self.toggle_impur)


        self.chooseRatioSolver.currentIndexChanged.connect(self.toggle_calb)
        self.chooseLamSolver.currentIndexChanged.connect(self.allow_LamSolv)
        self.chooseTransform.currentIndexChanged.connect(self.toggle_transform)
        self.chooseSolver.currentIndexChanged.connect(self.on_solver_changed)

        self.lineEdit_Shot.editingFinished.connect( self.change_shot)
        self.main_tab.currentChanged.connect(self.updatePanels)




        self._new_thread()


        self.setCentralWidget(self.centralwidget)
        self.resize(int(self.setting['screen_width']/1.5), int(self.setting['screen_height']/1.5) + 305)
        self.setCenter()

        self.setValues()

        self.tmin_spin.valueChanged.connect( self.tminChanged)
        self.tmax_spin.valueChanged.connect( self.tmaxChanged)
        


    def toggle_calb(self, value):
        value = ( value == 0 )
        if self.tokamak.allow_self_calibration and hasattr(self,'Calb_spins'):
            for i in range(len(self.tokamak.dets_index)):
                    self.Calb_spins[i].setEnabled(value)
    def allow_LamSolv(self, value):
        self.manual_regularization.setEnabled( value == 6) #manual


    def on_solver_changed(self, value):
        if self.chooseSolver.currentData() == 'phantom':
            self.manual_regularization.setEnabled(False)
            self.chooseLamSolver.setEnabled(False)
        else:
            self.chooseLamSolver.setEnabled(True)
            self.allow_LamSolv(self.chooseLamSolver.currentIndex() )


    def toggle_reconstruct(self, value):
        self.SVD_box.setEnabled(value)
        self.post_box.setEnabled(value)
        self.groupBox_4.setEnabled(value)
        self.post_box.setEnabled(value)
        self.asym_box.setEnabled(value)
        self.saw_box.setEnabled(value)
        self.impur_box.setEnabled(value)
        self.polnum_box.setEnabled(value)


        self.main_tab.setTabEnabled(self.tables_dict['Main'],value)
        self.left_tab.setTabEnabled(self.tables_dict['Solvers'],value)
        self.left_tab.setTabEnabled(self.tables_dict['Transformations'],value)



    def toggleSVD(self, value):
        self.main_tab.setTabEnabled(self.tables_dict['SVD'],value)



    def toggle_post(self,value):
        self.main_tab.setTabEnabled(self.tables_dict['Position'],value)
        self.main_tab.setTabEnabled(self.tables_dict['Emissivity'],value)
        if 'Equilibrium' in self.tables_dict:
            self.main_tab.setTabEnabled(self.tables_dict['Equilibrium'],value)
        self.main_tab.setTabEnabled(self.tables_dict['Convergence'],value)
    def toggle_asym(self,value):
        self.main_tab.setTabEnabled(self.tables_dict['Asymmetry'],value)

    def toggle_saw(self,value):
        self.main_tab.setTabEnabled(self.tables_dict['Sawtooths'],value)

    def toggle_impur(self,value):
        self.main_tab.setTabEnabled(self.tables_dict['Impurities'],value)

    def toggle_polnum(self,value):
        self.main_tab.setTabEnabled(self.tables_dict['Poloidal mode'],value)


    def toggle_transform(self,value):

        self.transform_label_r.setEnabled(value in [1,2,3,5,6,7])
        self.transform_spin_r.setEnabled(value in [1,2,3,5,6,7] )
        self.transform_label_a.setEnabled(value in [1,2,3,5,6,7])
        self.transform_spin_a.setEnabled(value in [1,2,3,5,6,7] )

    def toggle_boundary(self, value):
        self.boundary_width_label.setEnabled( not value)
        self.boundary_width_spin.setEnabled( not value)
        self.boundary_width_spin.setEnabled( not value)
        

    def enableOutputChanged(self, value):
        pass


    def setCenter(self):
        center_on_screen(self)

    def showSetting(self):

        self.getValues()

        setting, tokamak =  TestData(self)

        if setting is None:
            return
        self.setting = setting
        self.tokamak = tokamak
        self.tokamak2 = tokamak

        from pytomo.gui.data_preprocessing import DataSettingWindow
        win=DataSettingWindow(self)
        win.show()
        self.setValues()

    def showConfig(self):
        """Window with all entries of the configuration file (gui/config_window.py)."""
        from pytomo.gui.config_window import ConfigWindow
        self.getValues()
        path = os.path.join(self.setting['local_path'], 'tomography.cfg')
        self.config_window = ConfigWindow(path, self.setting, self.applyConfig, self)
        self.config_window.show()

    def applyConfig(self, values):
        """Settings from the configuration window: into the settings, the GUI and the tokamak."""
        self.getValues()
        values = dict(values)
        for key in ('output_path', 'tmp_folder'):
            if key in values:
                values[key] = os.path.expanduser(os.path.expandvars(os.path.normpath(values[key]))) + os.sep
        self.setting.update(values)
        config.normalize_options(self.setting)
        for key in values:
            if hasattr(self.tokamak, key) and key not in ('shot', 'tok_index'):
                setattr(self.tokamak, key, self.setting[key])
        self.setValues()

    def showDialogOutput(self):
        if os.path.isdir(self.lineEdit_output.text()):
            path = self.lineEdit_output.text()
        else:
            path = os.path.normpath(os.path.dirname(sys.argv[0]))
        DirectoryNameOutput = QFileDialog.getExistingDirectory(self, 'Save to Directory', path)
        if DirectoryNameOutput is not None:
            self.lineEdit_output.setText(str(DirectoryNameOutput))

    def regularizationChanged(self, value):
        state = is_anisotropic(self.chooseRegularization.currentData())
        for w in (self.Anis_spin, self.Anis_label, self.Pedestal_spin, self.Pedestal_label):
            w.setEnabled(state)
        
 
        
    def tminChanged(self,value):
        if self.tmax < value:
            self.tmax_spin.setValue(value)
        self.tmin_spin.setValue(value)
        self.tmin = value
        self.tokamak.tmin = self.tmin

    def tmaxChanged(self,value):
        if self.tmin > value:
            self.tmin_spin.setValue(value)
        self.tmax_spin.setValue(value)
        self.tmax = value
        self.tokamak.tmax = self.tmax

    def getValues(self):
        #print 'getValues',self.tokamak.index
        """
        Load data from GUI and save them to file
        """
 

        self.tmax = self.tmax_spin.value()
        self.tmin = self.tmin_spin.value()
        self.tokamak.tmax = self.tmax
        self.tokamak.tmin = self.tmin

        self.gui = True
        try:
            self.shot = int(self.lineEdit_Shot.text())
        except:
            QMessageBox.warning(self,"Wrong discharge number", "Write here an appropriate discharge number ",QMessageBox.StandardButton.Ok)

        self.setting['shot'] = self.shot

        self.rapid_blocks = self.Rapid_spin.value()
        self.ifishmax = self.Fisher_spin.value()
        self.man_regularization = self.manual_regularization.value()

        self.solver = self.chooseSolver.currentData()
        self.ratiosolver = self.chooseRatioSolver.currentData()
        self.lambda_solver = self.chooseLamSolver.currentIndex()
        self.lambda_solver = ['gcv','press','aic','aicc','bic','chi2','manual'][self.lambda_solver]
        if self.lambda_solver == 'manual':
            self.lambda_solver = str(self.man_regularization)
 
        if self.ratiosolver == 'none' and self.tokamak.allow_self_calibration:
            config.calb = np.ones(self.tokamak.Ndets)
            for i in range(self.tokamak.Ndets):
                try:
                    config.calb[i] = self.Calb_spins[i].value()
                except:
                    pass
                
                
        self.nx=self.nx_spin.value()
        self.ny=self.ny_spin.value()
        self.regularization = self.chooseRegularization.currentData()
        self.rem_back = self.Background.isChecked()
        self.plot_loglin = self.loglin.isChecked()

        self.plot_svd = self.SVD_box.isChecked()
        self.reconstruct = self.reconstruct_box.isChecked()
        self.plot_poloidal_spectrum = self.polnum_box.isChecked()
        self.postprocessing = self.post_box.isChecked()
        self.asymmetry = self.asym_box.isChecked()
        self.sawtooths = self.saw_box.isChecked()
        self.impurities = self.impur_box.isChecked()
        self.postprocessing |= self.impurities
        self.tok_index = self.chooseTokamak.currentIndex()
        self.diagnostic = config.DIAGNOSTICS[self.tok_index]
        self.enable_output = self.enableOutput.isChecked()
        self.positive_constrain = self.Positivity.isChecked()
        self.rgmin = 10**(-self.mfi_positivity.value())

      
        if self.enable_output:
            self.output_path = str(self.lineEdit_output.text())

        self.danis= self.Anis_spin.value()
        self.pedestal = self.Pedestal_spin.value()
        self.boundary = self.Precision_spin.value() if self.Allowboundary.isChecked() else -1


        #==========  transformations =========================
        self.boundary_width = self.boundary_width_spin.value()
        self.transform_order_a = self.transform_spin_a.value()
        self.transform_order_r = self.transform_spin_r.value()

        self.transform_index = self.chooseTransform.currentIndex()


        #BUG very ugly solution!!
        for a in list(vars(self.tokamak).keys()):              # load all data from class
            if a not in ('shot','tok_index') and hasattr(self,a):
                setattr(self.tokamak,a, getattr(self, a))

        for i in self.setting:
            if hasattr(self,i):
                self.setting[i] = getattr(self,i)


    def setValues(self):
        """
        Load data from dictionary and set them to the GUI
        """
        
        for i in self.setting:
            setattr(self,i, self.setting[i])
        
        
        try:
            self.tokamak = self.tokamak_tmp
        except:
            pass

        for a in list(vars(self.tokamak).keys()):              # load all data from class
            setattr(self,a, getattr(self.tokamak,a))
            
        self.Allowboundary.setChecked(self.boundary>=0)
        self.Rapid_spin.setValue(self.rapid_blocks)
   
        self.Fisher_spin.setValue(self.ifishmax)

        self.Background.setChecked(self.rem_back)
        self.loglin.setChecked(self.plot_loglin)

        self.nx_spin.setValue(int(self.nx))
        self.ny_spin.setValue(int(self.ny))
        self.lineEdit_output.setText(self.output_path)
        self.lineEdit_Shot.setText(str(self.shot))
        self.chooseTokamak.setCurrentIndex(self.tok_index)
        self.chooseRegularization.setCurrentIndex(self.chooseRegularization.findData(self.regularization))

        self.chooseSolver.setCurrentIndex(self.chooseSolver.findData(self.solver))
        self.chooseRatioSolver.setCurrentIndex(self.chooseRatioSolver.findData(self.ratiosolver))
        
        lam_solvers = ['gcv','press','aic', 'aicc','bic','chi2','manual']
        if self.lambda_solver in lam_solvers:
            ind = [i for i,n in enumerate( lam_solvers) if n == self.lambda_solver ]
            self.chooseLamSolver.setCurrentIndex(ind[0])
            self.manual_regularization.setValue(0.75)
        else:
            try: self.manual_regularization.setValue(float(self.lambda_solver))
            except: raise Exception( 'unknown lambda solver '+str(self.lambda_solver))
            self.chooseLamSolver.setCurrentIndex(6) #manual

        self.Positivity.setChecked(self.positive_constrain)
        self.mfi_positivity.setValue(-np.log10(self.rgmin))


        if hasattr(self,'Calb_spins'):
            if np.all([ np.isscalar(i) for i in self.tokamak.calb_0]):
                calb =         self.tokamak.get_calb()
                for i in range(self.tokamak.Ndets):
                    self.Calb_spins[i].setValue(calb[i])


        if not is_anisotropic(self.regularization):
            for w in (self.Anis_spin, self.Anis_label, self.Pedestal_spin, self.Pedestal_label):
                w.setEnabled(False)
        self.enableOutput.setChecked(self.enable_output)

        if self.enableOutput == False:
            self.lineEdit_output.setEnabled(False)
            self.AdressButton_output.setEnabled(False)
    
        self.SVD_box.setChecked(self.plot_svd)
        self.post_box.setChecked(self.postprocessing)
        self.asym_box.setChecked(self.asymmetry)
        self.saw_box.setChecked(self.sawtooths)
        self.impur_box.setChecked(self.impurities)

        self.polnum_box.setChecked(self.plot_poloidal_spectrum)
        self.reconstruct_box.setChecked(self.reconstruct)

        self.toggle_post(self.postprocessing)
        self.toggle_asym(self.asymmetry)
        self.toggle_saw(self.sawtooths)
        self.toggle_impur(self.impurities)

        self.toggleSVD(self.plot_svd)
        self.toggle_polnum(self.plot_poloidal_spectrum)
        self.toggle_reconstruct(self.reconstruct)


        self.Precision_spin.setEnabled(self.boundary>=0)
        self.Precision_label.setEnabled(self.boundary>=0)
        self.Anis_spin.setValue(self.danis)
        self.Pedestal_spin.setValue(self.setting.get('pedestal', 0))
        self.Precision_spin.setValue(np.double(self.boundary))


        #==========  transformations =========================
        self.boundary_width_spin.setValue(self.boundary_width)
        self.transform_spin_r.setValue(self.transform_order_r)
        self.transform_spin_a.setValue(self.transform_order_a)

        self.chooseTransform.setCurrentIndex(-1)
        self.chooseTransform.setCurrentIndex(self.transform_index)
        
        self.toggle_transform(self.transform_index)

        self.tmin_spin.setRange(np.double(self.tokamak.min_tvec), np.double(self.tokamak.max_tvec))
        self.tmax_spin.setRange(np.double(self.tokamak.min_tvec), np.double(self.tokamak.max_tvec))

        self.tmin_spin.setValue(np.double(self.tmin))
        self.tmax_spin.setValue(np.double(self.tmax))

    def changeStartButton(self, state=0):
        """0: the button starts a reconstruction (START); otherwise it stops the running one."""
        for slot in (self.actionStart, self.killThread):
            try:
                self.START_button.clicked.disconnect(slot)
            except (TypeError, RuntimeError):     # was not connected
                pass
        self.START_button.setEnabled(True)
        if state == 0:
            while QApplication.overrideCursor() is not None:
                QApplication.restoreOverrideCursor()
            self.START_button.setText('START')
            self.START_button.clicked.connect(self.actionStart)
        else:
            self.START_button.setText('STOP')
            self.START_button.clicked.connect(self.killThread)

    def _new_thread(self):
        """A fresh worker thread for the next reconstruction, connected to the GUI. Every run
        gets its own: a thread keeps the analysis states of its run (saw_state, ...), and
        reusing one stopped during a multiprocess solve used to cause problems."""
        self.thread = MainThread(self)
        self.thread.output.connect(self.updateUi)
        self.thread.failed.connect(self.failed)
        self.thread.newValue.connect(self.progressBar.setValue)
        self.thread.finished.connect(self._thread_finished)

    def killThread(self):
        """
        STOP button: ask the worker thread to stop, without blocking the GUI. It stops at its
        next check -- within ~0.1 s during the solve, at the end of the current stage
        otherwise (data loading, plotting) -- and _thread_finished then resets the GUI.
        """
        if self.thread.isRunning():
            print("\n**********STOP REQUESTED**********\n")
            self.thread.requestInterruption()
            self.START_button.setText('STOPPING...')
            self.START_button.setEnabled(False)

    def _thread_finished(self):
        """The worker thread returned: stopped, failed, or done (updateUi has then already
        replaced it, so its signal is ignored here)."""
        if self.sender() is not self.thread:
            return
        if self.thread.isInterruptionRequested():
            self.progressBar.reset()
        self._new_thread()
        self.changeStartButton(0)


    def changeSawThreshold(self, threshold):
        if self.saw_state is None:
            return
        self.saw_state['threshold'] = threshold
        plot_sawtooths(self.saw_state, self.saw_canvas.figure, threshold)
        self.saw_canvas.draw_idle()

    def enable_outputs(self, enabled):
        for b in self.export_buttons:
            b.setEnabled(enabled)

    def _export_path(self, title, name, filters):
        folder = self.lineEdit_output.text() or os.path.expanduser('~')
        path, _ = QFileDialog.getSaveFileName(self, title, os.path.join(folder, name), filters)
        return path

    def exportData(self):
        path = self._export_path('Export reconstruction', 'tomography_%d.npz' % self.shot, 'NumPy (*.npz)')
        if path:
            save_results(path, self.results, self.tokamak)

    def exportPDF(self):
        path = self._export_path('Save figure', 'tomography_%d.pdf' % self.shot, 'PDF (*.pdf);;PNG (*.png)')
        if path:
            # PDF: every frame, one per page; PNG: the current frame only
            frames = range(1, self.rec_view.n_frames) if path.endswith('.pdf') else None
            with busy_cursor():
                self.rec_view.save_figure(path, frames)

    def exportMovie(self):
        path = self._export_path('Save movie', 'tomography_%d.mp4' % self.shot, 'Movie (*.mp4 *.gif)')
        if not path:
            return
        image_only = QMessageBox.question(
            self, "Save movie", "Include the brightness/data panel?",
            QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
            QMessageBox.StandardButton.Yes) == QMessageBox.StandardButton.No
        try:
            with busy_cursor():
                self.rec_view.save_movie(path, image_only=image_only)
        except RuntimeError as e:
            QMessageBox.warning(self, "Can't save movie", str(e), QMessageBox.StandardButton.Ok)

    def updateUi(self, output_list = None):
        """
        Refresh previews in GUI
        """

        self.progress = self.thread.progress   # used to control progressBar !!!
        self.actual_frame = 0
        tsteps = self.setting.get('tsteps', 2)
        if output_list:
            self.results = output_list['results']
            self.rec_view.set_results(self.results, self.tokamak)
            self.enable_outputs(True)
            tsteps = self.rec_view.n_frames - 1

        # the embedded canvas shows every time slice, not only with plot_all
        show = self.reconstruct and output_list is not None and tsteps > 1
        for w in (self.slider_rec, self.slider_rec_spin):
            w.setMaximum(tsteps)
            w.setValue(0)
            w.setVisible(show)
        self.changeImage_rec(0)

        svd = self.plot_svd and self.reconstruct and output_list is not None and tsteps > 1
        if svd:
            try:
                make_svd(output_list)
                self.svd_view.set_results(svd_residual(self.results, self.tokamak), self.tokamak,
                                          symmetric=True)
            except Exception as e:
                QMessageBox.warning(self,"SVD problem", "SVD  failed\n "+str(e),QMessageBox.StandardButton.Ok)
                return 1
            self.Picture_SVD_1.set_figure(make_graphs_module.FIGURES.get('SVD_%d' % self.shot),
                                          'not enough time slices for %d modes' % self.setting['n_svd_show'])
        for w in (self.slider_SVD, self.slider_SVD_spin):
            w.setMaximum(max(tsteps, 1))
            w.setValue(0)
            w.setVisible(svd)
        self.changeImage_SVD(0)
            
        # asymmetry: drawn from the analysis state for any slice (frame 0 = time overview)
        self.asym_state = getattr(self.thread, 'asym_state', None)
        n_asym = 0 if self.asym_state is None else len(self.asym_state['tvec'])
        for w in (self.slider_Asymmetry, self.slider_Asymmetry_spin):
            w.setMaximum(max(n_asym, 1))
            w.setVisible(n_asym > 1)
        self.changeImage_Asym(0 if n_asym > 1 else 1)
                
            
        
        if self.postprocessing :
            images = {  self.Picture_position_1:'xmass',\
                        self.Picture_position_2:'ymass',\
                        self.Picture_emis_1:'power',\
                        self.Picture_emis_2:'profile',\

                        self.Picture_advanced2_1:'lam',\
                        self.Picture_advanced2_2:'chi2'  }
            if self.post_proces_equi:
                images.update({self.Picture_advanced_1:'shafr_shift',\
                        self.Picture_advanced_2:'elongation'})
            
            for panel, name in images.items():
                panel.set_figure(make_graphs_module.FIGURES.get('%s_%d' % (name, self.shot)))
                
        self.saw_state = getattr(self.thread, 'saw_state', None)
        if self.sawtooths and self.saw_state is not None:
            if self.saw_threshold.value() == self.saw_state['threshold']:
                self.changeSawThreshold(self.saw_state['threshold'])
            self.saw_threshold.setValue(self.saw_state['threshold'])

        # impurities: drawn from the analysis state (frame 0 = time overview)
        self.imp_state = getattr(self.thread, 'imp_state', None)
        self._imp_shown = None          # new results: the impurity figure has to be rebuilt
        n_imp = 0 if self.imp_state is None else len(self.imp_state['tvec'])
        for w in (self.slider_Impur, self.slider_Impur_spin):
            w.setMaximum(max(n_imp, 1))
            w.setVisible(n_imp > 1)
        if self.impurities and self.reconstruct and self.imp_state is None:
            self.Picture_Impur.set_figure(None, 'no radiation models (Bremsstrahlung_%d.npz)' % self.shot)
        self.changeImage_Impur(0 if n_imp > 1 else 1)
            

        if self.plot_poloidal_spectrum:
            self.Picture_polnum_1.set_figure(make_graphs_module.FIGURES.get('PoloidalModeNumber'))
            self.main_tab.setCurrentIndex(5)
     
        self.progressBar.setValue(100)
        self.thread.wait()        # emitting the output is the last thing the thread does
        self._new_thread()
        self.changeStartButton(0)


        print('DONE')

    def changeImage_rec(self, number):
        self.actual_frame = number
        self.rec_view.show_frame(number)

    def change_shot(self):
        self.getValues()
        self.change_overview_plots()

    def change_overview_plots(self):
    
        img_path = self.local_path+'/geometry/'+self.tokamak.name+'/overview_plots/overview_%d.png'%self.setting['shot']
        if os.path.isfile(img_path):
            image = QPixmap(img_path)
            image.setDevicePixelRatio(qtscale)
            rect = QRect(78, 60, 730, 485)
            image = image.copy(rect)
            self.OverviewPlot.setPixmap(image)

    def changeImage_SVD(self, number):
        """Slider 0: the SVD modes; otherwise the slice without the first mode (live view)."""
        self.actual_frame = number
        overview = number == 0 or not self.svd_view._artists
        self.Picture_SVD_1.setVisible(overview)
        self.svd_view.setVisible(not overview)
        self.svd_view_toolbar.setVisible(not overview)
        if not overview:
            self.svd_view.show_frame(number)

    def updatePanels(self,panel_ind):
        #update position in the actual panel
        name = [name for name,ind in list(self.tables_dict.items()) if ind == panel_ind]

        if 'Main' in name: 
            self.changeImage_rec(self.actual_frame)
            self.slider_rec.setValue(self.actual_frame)
        if 'SVD' in name: 
            self.changeImage_SVD(self.actual_frame)
            self.slider_SVD.setValue(self.actual_frame)
        if 'Asymmetry'in name: 
            self.changeImage_Asym(self.actual_frame)
            self.slider_Asymmetry.setValue(self.actual_frame)
        if 'Impurities' in name:  
            self.changeImage_Impur(self.actual_frame)
            self.slider_Impur.setValue(self.actual_frame)

        
    def changeImage_Asym(self, number):
        from pytomo.analysis.asymmetries import asymmetry_overview, asymmetry_slice
        state = getattr(self, 'asym_state', None)
        if state is None:
            return
        n = len(state['tvec'])
        if number == 0 and n > 1:
            self.Picture_asymmetry.draw_with(lambda fig: asymmetry_overview(state, fig))
        else:
            jt = min(max(number, 1), n) - 1
            self.Picture_asymmetry.draw_with(lambda fig: asymmetry_slice(state, fig, jt))

    def changeImage_Impur(self, number):
        """Slider 0: the time overview; otherwise the profiles of that slice."""
        from pytomo.analysis.imp_analysis import ImpurityPlot, impurity_overview
        state = getattr(self, 'imp_state', None)
        if state is None:
            return
        n = len(state['tvec'])
        overview = number == 0 and n > 1
        # The figure is rebuilt only when the view or the results change. Moving to another
        # slice just pushes its profiles into the artists ImpurityPlot already made --
        # rebuilding three axes per slider step took ~110 ms, most of it in Axes.cla.
        if (id(state), overview) != getattr(self, '_imp_shown', None):
            self._imp_shown = (id(state), overview)
            self.imp_plot = None
            if overview:
                self.Picture_Impur.draw_with(lambda fig: impurity_overview(state, fig))
            else:
                def build(fig):
                    self.imp_plot = ImpurityPlot(state, fig)
                self.Picture_Impur.draw_with(build)
        if overview or self.imp_plot is None:
            return
        self.imp_plot.update(min(max(number, 1), n) - 1)
        self.Picture_Impur.canvas.draw_idle()

    def failed(self, error):
        print("Reconstruction failed ")
        gc.collect()

        if error == 2:
            QMessageBox.warning(self ,"Error",  "Not enough of operation memory,\
                            select shorter time interval" ,QMessageBox.StandardButton.Ok)
        else:
            QMessageBox.warning(self,"Execution problem", "Reconstruction failed ",QMessageBox.StandardButton.Ok)

    def actionStart(self):
        """
        Function called when START button pressed.
        """
        print('START...')

        make_graphs_module.FIGURES.clear()
        self.getValues()

        setting, tokamak =  TestData(self)
        if setting is None:
            return
        

        self.setting = setting
        self.tokamak = tokamak


        ##########    setup tokamak ######################

        self.tokamak.prepare_tokamak()
        self.progressBar.setValue(1)

        ind_min,ind_max = self.tokamak.tvec.searchsorted([self.tmin,self.tmax])+1
        steps = int((self.tmax-self.tmin)*self.tokamak.sample_freq)//self.data_undersampling
        
        from pytomo.shared_modules import cpu_count
        ncpu = cpu_count()
        ncpu = min(ncpu, 8)
     
        if rcParams['backend'].lower() == 'agg':
            speed = 100*ncpu
        else:
            speed = 100
        if self.enableOutput.isChecked():
            speed /= 10
            
     
        if (steps > speed) and self.plot_all and self.reconstruct:
            reply = QMessageBox.question(self, 'Message', "Are you sure that you want to plot all "+str(steps)
                                        +" snapshots? \n It can take quite long...", QMessageBox.StandardButton.Yes, QMessageBox.StandardButton.No)
            if reply == QMessageBox.StandardButton.No:
                self.progressBar.reset()
                return
        
        #try:
            #FreeMemory=int(os.popen("free -m").readlines()[2].split()[3])
        #except:
            #FreeMemory = 1e4
        #if (np.double(steps)*np.double(self.nx*self.ny)*16.0  > FreeMemory*1e6 and self.reconstruct) and  not (self.solver == 2 and self.ratiosolver in [0,2]):   #limit of memory usage
            #print('free memory ', FreeMemory*1e6, np.double(steps)*np.double(self.nx*self.ny)*16.0)
            #QMessageBox.warning(self,"Setting error", "Array is too big \n Use lower resolution or less timeslices"  ,QMessageBox.Ok)
            #return
      
      
        import shutil

        #print('Not cleaning TMP!')
       
        try:
            
            debug('clean tmp')
            #print('BUG no clean tmp')
            shutil.rmtree(setting['tmp_folder'])
        except Exception as e:
            print('cleaning of the TMP folder %s has failured'%setting['tmp_folder'], e)
            print(os.listdir(setting['tmp_folder'] ))
        
        
        try:
            if not os.path.exists(setting['tmp_folder']):
                os.mkdir(setting['tmp_folder'])
        except Exception as e:
            time.sleep(0.1)
            os.mkdir(setting['tmp_folder'])
                
 
       
        if self.reconstruct:
            self.thread.prepare(self.setting, self.tokamak)
            self.thread.start()
            self.changeStartButton(1)
            QApplication.setOverrideCursor(Qt.CursorShape.BusyCursor)
        elif self.plot_poloidal_spectrum  and not self.reconstruct :
            self.updateUi(None)
        else:
            QMessageBox.warning(self,"Missing action", 'Select an action on "Actions" list' ,QMessageBox.StandardButton.Ok)

        try:
            from sksparse.cholmod import  cholesky
            
        except:
            QMessageBox.warning(self,"Import Error", "Can't find Cholesky decomposition for sparse matrices (module scikit.sparse) !!! \n Falling back to slower version" ,QMessageBox.StandardButton.Ok)


class MainThread(QThread):
    """
    Class running  in separated thread, call main solving function "main.py"
    """
    newValue = Signal(int)
    failed = Signal(int)
    output = Signal(dict)

    
    
    def __init__(self, parent):
        QThread.__init__(self, parent)
        self.setObjectName('PyTOMO') 
        self.progress = IterateProgress(self,parent.progressBar)
        self.parent = parent
        self.saw_state = None
        self.asym_state = None
        self.imp_state = None

    def prepare(self,setting, tokamak):
        self.setting = setting
        self.tokamak = tokamak

    def run(self):
        print('RUN')

        try:
            output_list = tomography(self.setting, self.tokamak,  self.progress)
        except (KeyboardInterrupt, InterruptedError):
            self.newValue.emit(0)
            return
        
        except MemoryError as e:
            print("memory error detected"+ str(e))
            self.failed.emit(2)
            self.newValue.emit(0)
            
            self.failed.emit( 2)
            self.newValue.emit(0)
            
            
            return
        except Exception as e:
            print("some error detected"+ str(e))
            self.failed.emit(1)
            self.newValue.emit(0)
            traceback.print_exc()
            return
        
        if hasattr(self,'isInterruptionRequested') and self.isInterruptionRequested():
            self.newValue.emit(0)
            return
        
        try:
            make_graphs(output_list, False)        # gnuplot can plot in separated thread
            self.progress.iterateStep()
            if self.parent.plot_svd:
                make_graphs(output_list, True)
                self.progress.iterateStep()


        except KeyboardInterrupt:
            self.newValue.emit(0)
        except Exception as e:
            print("Plotting failed"+ str(e))
            self.failed.emit( 1)
            self.newValue.emit(0)
            traceback.print_exc()
            return
        
        
        
        if hasattr(self,'isInterruptionRequested') and self.isInterruptionRequested():
            self.newValue.emit(0)
            traceback.print_exc()
            return
        
        try:

            # Each of these stages can run for a while and none of them checks for a Stop
            # request internally, so without a check between them a Stop only ever took
            # effect once the whole block had already finished.
            if self.setting['postprocessing'] and self.setting['reconstruct'] and self.setting['tsteps']>1 and not self.setting.get('fast_plot', False):
                postprocessing_plot(output_list)
                self.progress.iterateStep()

            if self.isInterruptionRequested():
                raise InterruptedError('Externally interrupted!')

            if self.setting['sawtooths'] and self.setting['reconstruct']:
                self.saw_state = sawtooths_detection(output_list)
                self.progress.iterateStep()

            if self.isInterruptionRequested():
                raise InterruptedError('Externally interrupted!')

            if self.setting['impurities'] and self.setting['reconstruct']:
                self.imp_state = imp_analysis(output_list)
                self.progress.iterateStep()

            if self.isInterruptionRequested():
                raise InterruptedError('Externally interrupted!')

            if self.setting['plot_poloidal_spectrum'] and self.setting['reconstruct']:
                CalcPoloidalModeSpectrum(output_list)
                self.progress.iterateStep()

            if self.isInterruptionRequested():
                raise InterruptedError('Externally interrupted!')

            if self.setting['asymmetry'] and self.setting['reconstruct']:
                from pytomo.analysis.asymmetries import EvalAsymmetry
                self.asym_state = EvalAsymmetry(output_list)
                self.progress.iterateStep()

        except (KeyboardInterrupt, InterruptedError):
            self.newValue.emit(0)
            return
        except Exception as e:
            print("Asymmetry failed"+ str(e))
            self.failed.emit( 1)
            self.newValue.emit(0)
            traceback.print_exc()
            return
   
        self.output.emit(output_list)


class IterateProgress(QObject):
    """
    Class controling the progress bar: the run is split into `numSteps` steps (tomography()
    sets them), and a long step can report how far it has got with setStageFraction.
    """

    def __init__(self,parent,progressBar):
        super().__init__()
        self.progressBar = progressBar
        self.parent = parent
        self.value = 0
        self.Step = 0
        self.numSteps = 1

    def setNumSteps(self, num):
        """Start of a run: `num` steps in all, none done yet."""
        self.numSteps = num
        self.Step = 0
        self.value = 0

    def iterateStep(self, steps = 1):
        self.Step += steps
        self.value = max([self.Step * 100.0/(self.numSteps), self.value])
        self.parent.newValue.emit(int(self.value))

    def setStageFraction(self, fraction, weight=1):
        """The step(s) under way, `weight` of them, are `fraction` (0..1) done; iterateStep(weight)
        then completes them."""
        value = min((self.Step + fraction * weight) * 100.0 / self.numSteps, 100)
        if int(value) > int(self.value):
            self.value = value
            self.parent.newValue.emit(int(self.value))

    def setValue(self,value):
        self.value = value
        self.parent.newValue.emit(int(self.value))


def TestData(tomography_object):
    """
    Check if data settings are correct
    """

    tomography_object.getValues()
    

    new_setting = 1
    setting = tomography_object.setting
    tokamak = tomography_object.tokamak
    setting['tokamak_tmp'] = tokamak
    
    
    

    try:
        setting['shot'] = int(tomography_object.lineEdit_Shot.text())  #shot is expected as integer, multiple shots are not supported
        setting['nx']=tomography_object.nx_spin.value()
        setting['ny']=tomography_object.ny_spin.value()

        if setting['tok_index'] != tomography_object.chooseTokamak.currentIndex():
            tokamak.wrong_dets = []


        setting['tmin']=tomography_object.tmin
        setting['tmax']=tomography_object.tmax

        enable_output = tomography_object.enableOutput.isChecked()
        if enable_output:
            try:
                 output_path = str(tomography_object.lineEdit_output.text())
            except:
                QMessageBox.warning(tomography_object,"Input error", "Output path couldn't be loaded \n Disabling output"  ,QMessageBox.StandardButton.Ok)
                enable_output = False
                tomography_object.enableOutput.setChecked(False)
                tomography_object.lineEdit_output.setEnabled(False)
                tomography_object.AdressButton_output.setEnabled(False)
                return

    except NameError as details:
        QMessageBox.warning(tomography_object,"Input error", details.message ,QMessageBox.StandardButton.Ok)
        return None,None
    except:
        QMessageBox.warning(tomography_object,"Input error", "Check input values, shot is expected as integer"  ,QMessageBox.StandardButton.Ok)
        return None,None
    if enable_output:
        if not os.path.isdir( output_path):
            os.makedirs(output_path)

    try:
        new_setting = setting.copy()
        new_tokamak = loaddata(setting)
        new_setting['tokamak_tmp'] = new_tokamak
        

        if enable_output:
            os.listdir(output_path)
    except IOError as details:
        QMessageBox.warning(tomography_object,"Error", "File doesn't exist: "+ str(details.filename)   ,QMessageBox.StandardButton.Ok)
        #raise
        return None,None
    except OSError as details:
        QMessageBox.warning(tomography_object,"Error", "Folder doesn't exist: "+ str(details.filename)   ,QMessageBox.StandardButton.Ok)
        #raise
        return None,None
    except NameError as details:
        QMessageBox.warning(tomography_object,"Error", details.message ,QMessageBox.StandardButton.Ok)
        #raise
        return None,None
    except MemoryError:
        QMessageBox.warning(tomography_object,"Error",  "Not enough of operation memory, select shorter time interval" ,QMessageBox.StandardButton.Ok)
        #raise
        return None,None
    except:
        QMessageBox.warning(tomography_object,"Unknown Error", "Data couldn't be loaded\nIf you changed tokamak now\ntry to remove  tomography.npy file",QMessageBox.StandardButton.Ok)
        #raise
        return None,None
    List =  os.listdir('./')

    return new_setting, new_tokamak   # the data are not loaded twice now

def main(setting, tokamak):
    


    app = QApplication(sys.argv)
    app.setStyle(QStyleFactory.create("Fusion"))  # "plastique" does not exist in Qt 6
    new_font = app.font()
    new_font.setPointSize(  12 )
    app.setFont( new_font )
    #setting['screen_width']  = app.desktop().screenGeometry().width()
    #setting['screen_height'] = app.desktop().screenGeometry().height()
    setting['screen_width']  = 1920
    setting['screen_height'] = 1080

    myapp = MainWindow(setting, tokamak)
    #app.resize(1050, 650)

    myapp.show()
    app.exec()

    # Tearing down this widget tree the ordinary way (leaving it to Python's own
    # interpreter shutdown) crashes: reference cycles from signal/slot connections (e.g.
    # self.thread.output.connect(self.updateUi)) keep MainWindow and its children alive
    # until the cyclic garbage collector's final sweep at process exit, whose destruction
    # order conflicts with Qt's own C++ parent-child ownership of the same deeply nested
    # widget tree (QMainWindow -> QTabWidget -> ... -> QGridLayout -> QVBoxLayout) -- a
    # well-known PyQt/sip shutdown hazard, not a bug in this app's own logic. Forcing Qt to
    # delete the C++ objects itself before Python's GC gets to them avoids it; tests/test_gui.py
    # uses the same pattern for the same reason.
    myapp.close()
    myapp.deleteLater()
    app.processEvents()



