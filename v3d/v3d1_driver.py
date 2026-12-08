from pydfnworks import *
import os
DFN = DFNWORKS(os.getcwd() + "/output", dfnFlow_file=os.getcwd() + '/fehmn.files', ncpu=2)
DFN.params['domainSize']['value'] = [100, 100, 100]
DFN.params['h']['value'] = 1.0
DFN.params['boundaryFaces']['value'] = [1, 1, 1, 1, 0, 0]
DFN.params['seed']['value'] = 1
DFN.add_user_fract(shape='rect', radii=60.0, translation=[0, 0, 0], normal_vector=[0, 0, 1], aperture=1.0e-4)
DFN.add_user_fract(shape='rect', radii=3.0, translation=[40, 40, 0], normal_vector=[1, 0, 0], aperture=1.0e-4)  # tiny companion: dfnWorks needs an intersection
DFN.make_working_directory(delete=True)
DFN.check_input()
DFN.create_network()
DFN.set_flow_solver("FEHM")
DFN.mesh_network(uniform_mesh=True)
DFN.correct_stor_file()
DFN.fehm()
