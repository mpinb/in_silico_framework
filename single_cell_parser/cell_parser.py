# In Silico Framework
# Copyright (C) 2025  Max Planck Institute for Neurobiology of Behavior - CAESAR
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

'''Read and parse a :class:`~single_cell_parser.cell.Cell` object from a NEURON :ref:`morphology_file_format` file.
'''

import warnings, traceback
from neuron import h
import numpy as np
import math
from .io.morphology import read_morphology
from .cell import PySection, Cell
from . import cell_modify_functions
import logging
from pathlib import Path

__author__  = ["Robert Egger", "Arco Bast"]
__credits__ = ["Robert Egger", "Arco Bast"]
__date__    = "2012-03-08"

logger = logging.getLogger("ISF").getChild(__name__)

AXON_REPLACEMENT_TYPES = ("hay2013", "bluepyopt")


class CellParser(object):
    '''Configure a :class:`~single_cell_parser.cell.Cell` object from a :ref:`morphology_file_format` file.
    
    This class is used to read a :ref:`morphology_file_format`  file and set up a :class:`~single_cell_parser.cell.Cell` object for single cell simulations.
    It segmentizes the morphology accroding to :cite:t:`hines2001neuron`, and sets the :class:`~single_cell_parser.cell.Cell` object's 
    membrane properties, mechanisms, and ion properties based on a :ref:`cell_parameters_format` file.
    
    Attributes:
        path (str): Path to the morphology file
        hoc_path (str): Path to the :ref:`hoc_file_format` morphology file (if the morphology is in the :ref:`hoc_file_format` format)
        swc_path (str): Path to the :ref:`swc_file_format` morphology file (if the morphology is in the :ref:`swc_file_format` format)
        membraneParams (dict): Membrane parameters
        cell_modify_functions_applied (bool): 
            Whether or not cell modify functions have already been applied. See: :func:`~single_cell_parser.cell_parser.CellParser.apply_cell_modify_functions`
        cell (:class:`~single_cell_parser.cell.Cell`): Cell object.
    '''
    cell = None

    def __init__(self, fn=''):
        '''
        Args:
            fn (str): Path to :ref:`morphology_file_format` file.
        '''
        if not fn: warnings.warn('No morphology file specified')
        self.path = fn
        self.hoc_path = ""
        self.swc_path = ""
        if Path(fn).suffix.lower() == ".hoc": self.hoc_path = fn
        elif Path(fn).suffix.lower() == ".swc": self.swc_path = fn
        self.membraneParams = {}
        self.cell_modify_functions_applied = False

    def spatialgraph_to_cell(
        self, 
        parameters=None, 
        axon=False, 
        scaleFunc=None,
        force_connect_soma_halfway=True,
        axon_replacement_type="hay2013"
        ):
        '''Create a :class:`~single_cell_parser.cell.Cell` object from the :ref:`morphology_file_format`.
        
        Reads a :ref:`morphology_file_format` file and sets up PySections and Cell object.
        
        Args:
            axon (bool): 
                Whether or not to add a custom axon initial segment (AIS) instead of the one in the morphology file. If ``True``, the AIS is created as specified by :paramref:`axon_replacement_type`.
            force_connect_soma_halfway (bool): 
                Force direct descendants of the soma to connect to the soma at :math:`x=0.5`.
                Sections that connect to soma at :math:`x=0` mess up the calculation of :math:`R_a`.
                In addition, this flag is useful for consistency for those morphologies where the soma geometry is ill-defined, or
                to preserve continuity between :ref:`swc_file_format` and :ref:`hoc_file_format` in those cases where :ref:`hoc_file_format` defines connectivity
                between soma and child sections in ways that :ref:`swc_file_format` can't define (i.e. continuous coordinate that lands in-between points)
                Default is ``True``. 
            axon_replacement_type (str):
                Which custom axon to create if :paramref:`axon` is ``True``.
                ``"hay2013"`` (default) creates an axon hillock, AIS and myelin according to :cite:t:`Hay_Schuermann_Markram_Segev_2013`.
                ``"bluepyopt"`` creates the two-section axon stub that bluepyopt uses to replace the axon of a morphology.

        Raises:
            ValueError: If :paramref:`axon_replacement_type` is not one of ``"hay2013"`` or ``"bluepyopt"``.

        See also:
            :meth:`~_create_ais_Hay2013` and :meth:`~_create_ais_bluepyopt` for how a custom AIS is created.
        
        .. deprecated:: 0.1.0
            The `scaleFunc` argument is deprecated and will be removed in a future version.
            To ensure simulation reproducability, scaleFunc should be specified in the parameters, as 
            described in :mod:`~single_cell_parser.cell_modify_funs`

        .. deprecated:: 0.1.0
            The ``parameters`` keyword is optional for this method. It was previously used to check for spines.
            Instead of passing parameters as a keyword, the :ref:`cell_parameters_format` file is used to apply biophysical mechanisms during :func:`set_up_biophysics`.
        
        '''
        if axon_replacement_type not in AXON_REPLACEMENT_TYPES:
            raise ValueError("Unknown axon_replacement_type '{}'. Must be one of {}".format(axon_replacement_type, AXON_REPLACEMENT_TYPES))
        # Skip reading axon in morph file if we build it manually
        label_map = {"axon": None, "myelin": None} if axon == True else {}
        edgeList = read_morphology(fn=self.path, remap_labels=label_map)
        self.cell = Cell()
        self.cell.hoc_path = self.hoc_path
        self.cell.swc_path = self.swc_path
        self.cell.path = self.path

        # 1. Create all Sections
        for secID, edge in enumerate(edgeList):
            sec = PySection(
                name=edge.hocLabel, 
                cell=self.cell.id, 
                label=edge.label
            )
            sec.secID = secID
            if sec.label != 'Soma':
                sec.parentx = edge.parentConnect
                sec.parentID = edge.parentID
            sec.set_3d_geometry(pts=edge.edgePts, diams=edge.diameterList)
            self.cell.sections.append(sec)
            if sec.label == 'Soma':
                self.cell.soma = sec

        ## add axon initial segment, myelin and nodes
        if axon and axon_replacement_type == "hay2013":
            self._create_ais_Hay2013()
        elif axon and axon_replacement_type == "bluepyopt":
            self._create_ais_bluepyopt()

        ## add dendritic spines (Rieke)
        try:
            if 'rieke_spines' in list(
                    parameters.spatialgraph_modify_functions.keys()):
                logger.warning("DeprecationWarning: The rieke_spines function is deprecated.")
                self.rieke_spines(parameters)
            else:
                logger.info("No spines are being added...")
        except AttributeError:
            pass

        # 2. Connect sections and create structures dict
        branchRoots = []
        for sec in self.cell.sections:
            if sec.label != 'Soma':
                if self.cell.sections[sec.parentID].label == 'Soma':
                    if force_connect_soma_halfway == True:
                        # unfortunately, necessary to enforce that nothing
                        # is connected to soma(0) b/c of ri computation in NEURON
                        sec.parentx = 0.5
                    elif sec.parentx < 1e-6: raise ValueError("Direct descendants of the soma should not connect at x=0.")
                sec.connect(self.cell.sections[sec.parentID], sec.parentx, 0.0)
                sr = h.SectionRef(sec=sec)
                sec.parent = sr.parent
                if sec.parent.label == 'Soma':
                    branchRoots.append(sec)
            if sec.label not in self.cell.structures:
                self.cell.structures[sec.label] = [sec]
            else:
                self.cell.structures[sec.label].append(sec)

        # create trees
        self.cell.tree = h.SectionList()
        self.cell.tree.wholetree(sec=self.cell.soma)
        for root in branchRoots:
            if root.label not in self.cell.branches:
                branch = h.SectionList()
                branch.subtree(sec=root)
                self.cell.branches[root.label] = [branch]
            else:
                branch = h.SectionList()
                branch.subtree(sec=root)
                self.cell.branches[root.label].append(branch)

        somaList = h.SectionList()
        somaList.append(sec=self.cell.soma)
        self.cell.branches['Soma'] = [somaList]

        # scale dendrites if necessary
        if scaleFunc:
            warnings.warn(
                'Keyword scaleFunc is deprecated! ' +
                'New: To ensure reproducability, scaleFunc should be ' +
                'specified in the parameters, as described in single_cell_parser.cell_modify_funs'
            )
            scaleFunc(self.cell)

    def set_up_biophysics(self, parameters, full=False):
        '''Initialize membrane properties.
        
        Default method for determining the compartment sizes for NEURON simulation, initializing membrane properties, and mechanisms.
        Properties are constants that are defined for an entire structure. Mechanisms have specific densities (not always uniform), and can be transient.
        Poperties are added to the section by executing the NEURON command ``sec.<property>=<value>``.
        
        - Properties:
            - :math:`C_m` (see :func:`insert_membrane_properties`)
            - :math:`R_a` (see :func:`insert_membrane_properties`)
            - ion properties (see :func:`_insert_ion_properties`)
        - Mechanisms:
            - range mechanisms (see :func:`insert_range_mechanisms`)
            
        The workflow is as follows:
        
        1. Add membrane properties to all structures (see :func:`insert_membrane_properties`).
        2. Determine the number of segments for each structure (see :func:`determine_nseg`).
        3. Add range mechanisms to all structures (see :func:`insert_range_mechanisms`).
        4. Add ion properties to all structures (see :func:`_insert_ion_properties`), if the ``ion`` keyword is present in the :ref:`cell_parameters_format` file.
        5. Add spines, if the ``spines`` keyword is present in the :ref:`cell_parameters_format` file.
            5.1 Add passive spines if ``pas`` is present in the range mechanisms (see :func:`_add_spines`).
            5.2 Add passive spines to anomalously rectifying membrane if ``ar`` is present in the range mechanisms (see :func:`_add_spines_ar`).
                
        Args:
            parameters (:class:`~single_cell_parser.parameters.NTParameterSet`): Neuron biophysical parameters, read from a :ref:`cell_parameters_format` file.
            full (bool): Whether or not to use full spatial discretization.
        '''
        for label in list(parameters.keys()):
            if label == 'filename':
                continue
            if label == 'cell_modify_functions':
                continue
            if label == 'spatialgraph_modify_functions':
                continue
            if label == 'discretization':
                continue
            if label == 'axon_replacement_type':
                continue
            if label == 'Myelin' and label not in self.cell.structures:
                logger.warning('No sections with label Myelin, skipping its parameters')
                continue
            #if not 'rieke_spines' in parameters.spatialgraph_modify_functions.keys():
            #    if label == 'SpineHead' or label == 'SpineNeck':
            #        continue
            logger.debug('    Adding membrane properties to %s' % label)
            self.insert_membrane_properties(label, parameters[label].properties)

        #  spatial discretization
        logger.debug('    Setting up spatial discretization...')
        if 'discretization' in parameters:
            f = parameters['discretization']['f']
            max_seg_length = parameters['discretization']['max_seg_length']
            self.determine_nseg(f=f, max_seg_length=max_seg_length, full=full)
        else:
            self.determine_nseg(full=full)

        for label in list(parameters.keys()):
            if label == 'filename':
                continue
            if label == 'cell_modify_functions':
                continue
            if label == 'spatialgraph_modify_functions':
                continue
            if label == 'discretization':
                continue
            if label == 'axon_replacement_type':
                continue
            if label == 'Myelin' and label not in self.cell.structures:
                continue
            try:
                if not 'rieke_spines' in list(
                        parameters.spatialgraph_modify_functions.keys()):
                    if label == 'SpineHead' or label == 'SpineNeck':
                        continue
            except AttributeError:
                pass
            
            logger.debug('    Adding membrane range mechanisms to %s' % label)
            self.insert_range_mechanisms(
                label,
                parameters[label].mechanisms.range)
            
            if 'ions' in parameters[label].properties:
                self._insert_ion_properties(
                    label,
                    parameters[label].properties.ions)
            
            #  add spines if desired
            if 'pas' in parameters[label].mechanisms.range\
                and 'spines' in parameters[label].properties:
                self._add_spines(
                    label, 
                    parameters[label].properties.spines)
            if 'ar' in parameters[label].mechanisms.range\
                and 'spines' in parameters[label].properties:
                self._add_spines_ar(
                    label, 
                    parameters[label].properties.spines)

        self.cell.neuron_param = parameters

    def apply_cell_modify_functions(self, parameters):
        """Apply cell modify functions to the cell object.
        
        Cell modify functions that appear in the :ref:`cell_parameters_format` file are applied to the cell object.
        For a list of possible cell modify functions, refer to :mod:`~single_cell_parser.cell_modify_functions`.
        
        Args:
            parameters (:class:`~single_cell_parser.parameters.NTParameterSet`): Neuron parameters, read from a :ref:`cell_parameters_format` file.
        """
        if 'cell_modify_functions' in list(parameters.keys()):
            if self.cell_modify_functions_applied == True:
                logger.warning('Cell modify functions have already been applied. We '+\
                'are now modifying the cell again. Please doublecheck, whether '+\
                'this is intended. This should not occur, if the cell is setup '+\
                'up using the recommended way, i.e. by calling '+\
                'single_cell_parser.create_cell')
            for funname in list(parameters.cell_modify_functions.keys()):
                kwargs = parameters.cell_modify_functions[funname]
                logger.info('Applying cell_modify_function {} with parameters {}'.
                         format(funname, str(kwargs)))
                fun = cell_modify_functions.get(funname)
                self.cell = fun(self.cell, **kwargs)
            self.cell_modify_functions_applied = True
        else:
            logger.info('No cell_modify_functions to apply')

        self.cell.neuron_param = parameters

    def get_cell(self):
        '''Returns cell if it is set up for simulations.
        
        Raises:
            RuntimeError: If cell is not set up.
            
        Returns:
            :class:`~single_cell_parser.cell.Cell`: Cell object.
        '''
        if self.cell is None:
            raise RuntimeError('Trying to start simulation with empty morphology')
        return self.cell

    def insert_membrane_properties(self, label, props):
        '''Inserts membrane properties into all structures named as :param:`label`.
        
        Args:
            label (str): Label of the structure.
            props (dict | :class:`~single_cell_parser.parameters.NTParameterSet`): Membrane properties. 
                Keys named ``spines`` or ``ions`` are ignored, 
                as they are taken care of by :func:`insert_range_mechanisms` and :func:`_insert_ion_properties`.
                
        Raises:
            RuntimeError: If the structure has not been parsed from the :ref:`morphology_file_format` file yet.
        '''
        if self.cell is None:
            raise RuntimeError(
                'Trying to insert membrane properties into empty morphology')
        if label != 'Soma' and label not in self.cell.structures:
            errstr = 'Trying to insert membrane properties, but %s has not' % label\
                               +' yet been parsed'
            raise RuntimeError(errstr)
        elif label == 'Soma' and not self.cell.soma:
            errstr = 'Trying to insert membrane properties, but %s has not' % label\
                               +' yet been parsed'
            raise RuntimeError(errstr)

        propStrings = []
        for prop in list(props.keys()):
            if prop == 'spines' or prop == 'ions':
                continue
            s = prop + '=' + str(props[prop])
            propStrings.append(s)

        for sec in self.cell.structures[label]:
            for s in propStrings:
                exec('sec.' + s)

    def insert_range_mechanisms(self, label, mechs):
        r'''Inserts range mechanisms into all structures named as :param:`label`.
        
        Args:
            label (str): Label of the structure.
            mechs (:class:`~single_cell_parser.parameters.NTParameterSet`): Range mechanisms. Must contain the key ``spatial`` to define the spatial distribution. Possible values for spatial distributions are given below.
            
        Raises:
            RuntimeError: If the structure has not been parsed from the :ref:`morphology_file_format` file yet.
            NotImplementedError: If the spatial distribution is not implemented.
                
        The following table lists the possible spatial keywords of ``mech``, the additional keys each spatial key requires, and the corresponding math equations.

        .. table:: Possible spatial keywords of ``mech``, the additional keys each spatial key requires, and the corresponding math equations.

            +------------------------+-----------------------------------------------------------------+-------------------------------------------------------------------------------------------------------------------------------------+
            | Spatial Key            | Additional Keys                                                 | Math Equation                                                                                                                       |
            +========================+=================================================================+=====================================================================================================================================+
            | uniform                | None                                                            | :math:`y = c`                                                                                                                       |
            +------------------------+-----------------------------------------------------------------+-------------------------------------------------------------------------------------------------------------------------------------+
            | linear                 | ``slope``, ``offset``                                           | :math:`y = \text{slope} \cdot x + \text{offset}`                                                                                    |
            +------------------------+-----------------------------------------------------------------+-------------------------------------------------------------------------------------------------------------------------------------+
            | linear_capped          | ``prox_value``, ``dist_value``, ``dist_value_distance``         | :math:`y = \min(\text{prox_value} + \frac{\text{dist_value} - \text{prox_value}}{\text{dist_value_distance}} x, \text{dist_value})` |
            +------------------------+-----------------------------------------------------------------+-------------------------------------------------------------------------------------------------------------------------------------+
            | exponential            | ``offset``, ``linScale``, ``_lambda``, ``xOffset``              | :math:`y = \text{offset} + \text{linScale} \cdot e^{-\frac{x - \text{xOffset}}{\lambda}}`                                           |
            +------------------------+-----------------------------------------------------------------+-------------------------------------------------------------------------------------------------------------------------------------+
            | capped_exponential     | ``offset``, ``linScale``, ``_lambda``, ``xOffset``, ``max_g``   | :math:`y = \min(\text{offset} + \text{linScale} \cdot e^{-\frac{x - \text{xOffset}}{\lambda}}, \text{max_g})`                       |
            +------------------------+-----------------------------------------------------------------+-------------------------------------------------------------------------------------------------------------------------------------+
            | sigmoid                | ``offset``, ``linScale``, ``xOffset``, ``width``                | :math:`y = \text{offset} + \frac{\text{linScale}}{1 + e^{\frac{x - \text{xOffset}}{\text{width}}}}`                                 |
            +------------------------+-----------------------------------------------------------------+-------------------------------------------------------------------------------------------------------------------------------------+
            | uniform_range          | ``begin``, ``end``, ``outsidescale``, ``outsidescale_sections`` | :math:`y = c` for :math:`\text{begin} \leq x \leq \text{end}`, :math:`y = c \cdot \text{outsidescale}` otherwise                    |
            +------------------------+-----------------------------------------------------------------+-------------------------------------------------------------------------------------------------------------------------------------+

        '''
        if self.cell is None:
            raise RuntimeError(
                'Trying to insert membrane properties into empty morphology')
        if label != 'Soma' and label not in self.cell.structures:
            errstr = 'Trying to insert membrane properties, but %s has not' % label\
                               +' yet been parsed'
            raise RuntimeError(errstr)
        elif label == 'Soma' and not self.cell.soma:
            errstr = 'Trying to insert membrane properties, but %s has not' % label\
                               +' yet been parsed'
            raise RuntimeError(errstr)

        for mechName in list(mechs.keys()):
            mech = mechs[mechName]
            logger.debug('        Inserting mechanism %s with spatial distribution %s' %(mechName, mech.spatial))
            
            if mech.spatial == 'uniform':
                ''' spatially uniform distribution'''
                paramStrings = []
                for param in list(mech.keys()):
                    if param == 'spatial':
                        continue
                    s = param + '=' + str(mech[param])
                    paramStrings.append(s)
                for sec in self.cell.structures[label]:
                    # sec are neuron sections, i.e. __nrnsec__0x-----
                    try:
                        sec.insert(mechName)
                    except ValueError as e:
                        logger.error(
                            "Could not insert range mechanism {} in label {}\n\
                            NEURON could not find range mechanism with name: {}.\n\
                            Did you build and import the mechanisms? \
                            If you are working on a distributed cluster, you should import the mechanisms on the server side as well.".format(mechName, label, mechName))
                        logger.error(traceback.format_exc())
                        raise e
                    for seg in sec:
                        for s in paramStrings:
                            if not '_ion' in mechName:
                                s = '.'.join(('seg', mechName, s))
                                try:
                                    exec(s)
                                except ValueError as e:
                                    logger.error(
                                        "NEURON Could not set range mechanism parameter {} in label {}\n Tried exectuing: {}.".format(mechName, label, s))
                                    logger.error(traceback.format_exc())
                                    raise e
                            else:
                                sec.push()
                                exec(s)
                                h.pop_section()

            elif mech.spatial == 'linear':
                ''' spatially linear distribution with slope'''
                maxDist = self.cell.max_distance(label)
                #                set origin to 0 of first branch with this label
                if label == 'Soma':
                    silent = h.distance(0, 0.0, sec=self.cell.soma)
                else:
                    for sec in self.cell.sections:
                        if sec.label != label:
                            continue
                        if sec.parent.label == 'Soma':
                            silent = h.distance(0, 0.0, sec=sec)
                            break
                relDistance = False
                if mech['distance'] == 'relative':
                    relDistance = True
                slope = mech['slope']
                offset = mech['offset']
                for sec in self.cell.structures[label]:
                    sec.insert(mechName)
                    for seg in sec:
                        paramStrings = []
                        for param in list(mech.keys()):
                            if param == 'spatial' or param == 'distance' or param == 'slope'\
                            or param == 'offset':
                                continue
                            dist = self.cell.distance_to_soma(sec, seg.x)
                            if relDistance:
                                dist = dist / maxDist
                            if slope > 0: # positive slope
                                rangeVarVal = min(mech[param] * (dist * slope + 1),
                                              mech[param] * offset)
                            else: 
                                rangeVarVal = max(mech[param] * (dist * slope + 1),
                                              mech[param] * offset)
                            s = param + '=' + str(rangeVarVal)
                            paramStrings.append(s)
                        for s in paramStrings:
                            s = '.'.join(('seg', mechName, s))
                            exec(s)
                            
            elif mech.spatial == 'linear_capped':
                ''' spatially linear distribution which reaches a constant value after a specified soma distance'''
                maxDist = self.cell.max_distance(label)
                #                set origin to 0 of first branch with this label
                if label == 'Soma':
                    silent = h.distance(0, 0.0, sec=self.cell.soma)
                else:
                    for sec in self.cell.sections:
                        if sec.label != label:
                            continue
                        if sec.parent.label == 'Soma':
                            silent = h.distance(0, 0.0, sec=sec)
                            break
                relDistance = False
                if mech['distance'] == 'relative':
                    relDistance = True
                param_name = mech['param_name']
                prox_value = mech['prox_value']
                dist_value = mech['dist_value']
                dist_value_distance = mech['dist_value_distance']
                for sec in self.cell.structures[label]:
                    sec.insert(mechName)
                    for seg in sec:
                        paramStrings = []
                        dist = self.cell.distance_to_soma(sec, seg.x)
                        if relDistance:
                            dist = dist / maxDist
                        if dist >= dist_value_distance:
                            value = dist_value
                        else:
                            value = prox_value+(dist_value-prox_value)/dist_value_distance*dist
                        s = param_name + '=' + str(value)
                        paramStrings.append(s)
                        s = '.'.join(('seg', mechName, s))
                        exec(s)
                        
            elif mech.spatial == 'exponential':
                ''' spatially exponential distribution:
                f(x) = offset + linScale*exp(_lambda*(x-xOffset))'''
                maxDist = self.cell.max_distance(label)
                #                set origin to 0 of first branch with this label
                if label == 'Soma':
                    silent = h.distance(0, 0.0, sec=self.cell.soma)
                else:
                    for sec in self.cell.sections:
                        if sec.label != label:
                            continue
                        if sec.parent.label == 'Soma':
                            silent = h.distance(0, 0.0, sec=sec)
                            break
                relDistance = False
                if mech['distance'] == 'relative':
                    relDistance = True
                offset = mech['offset']
                linScale = mech['linScale']
                _lambda = mech['_lambda']
                xOffset = mech['xOffset']
                for sec in self.cell.structures[label]:
                    sec.insert(mechName)
                    for seg in sec:
                        paramStrings = []
                        for param in list(mech.keys()):
                            if param == 'spatial' or param == 'distance' or param == 'offset'\
                            or param == 'linScale' or param == '_lambda' or param == 'xOffset':
                                continue
                            dist = h.distance(seg.x, sec=sec)
                            if relDistance:
                                dist = dist / maxDist
                            rangeVarVal = mech[param] * (
                                offset + linScale * np.exp(_lambda *
                                                           (dist - xOffset)))
                            s = param + '=' + str(rangeVarVal)
                            paramStrings.append(s)
                        for s in paramStrings:
                            s = '.'.join(('seg', mechName, s))
                            exec(s)

            elif mech.spatial == 'capped_exponential':
                ''' spatially exponential distribution until a maximum conductance, then uniform:
                exponential function: f(x) = offset + linScale*exp(_lambda*(x-xOffset))'''
                maxDist = self.cell.max_distance(label)
                #                set origin to 0 of first branch with this label
                if label == 'Soma':
                    silent = h.distance(0, 0.0, sec=self.cell.soma)
                else:
                    for sec in self.cell.sections:
                        if sec.label != label:
                            continue
                        if sec.parent.label == 'Soma':
                            silent = h.distance(0, 0.0, sec=sec)
                            break
                relDistance = False
                if mech['distance'] == 'relative':
                    relDistance = True
                offset = mech['offset']
                linScale = mech['linScale']
                _lambda = mech['_lambda']
                xOffset = mech['xOffset']
                max_g = mech['max_g']
                for sec in self.cell.structures[label]:
                    sec.insert(mechName)
                    for seg in sec:
                        paramStrings = []
                        for param in list(mech.keys()):
                            if param == 'spatial' or param == 'distance' or param == 'offset' or param == 'max_g'\
                            or param == 'linScale' or param == '_lambda' or param == 'xOffset':
                                continue
                            dist = h.distance(seg.x, sec=sec)
                            if relDistance:
                                dist = dist / maxDist
                            rangeVarVal = mech[param] * (
                                offset + linScale * np.exp(_lambda *
                                                           (dist - xOffset)))
                            if rangeVarVal < max_g:
                                s = param + '=' + str(rangeVarVal)
                                paramStrings.append(s)
                            elif rangeVarVal >= max_g:
                                s = param + '=' + str(max_g)
                                paramStrings.append(s)
                        for s in paramStrings:
                            s = '.'.join(('seg', mechName, s))
                            exec(s)

            elif mech.spatial == 'sigmoid':
                ''' spatially sigmoid distribution:
                f(x) = offset + linScale/(1+exp((x-xOffset)/width))'''
                maxDist = self.cell.max_distance(label)
                #                set origin to 0 of first branch with this label
                if label == 'Soma':
                    silent = h.distance(0, 0.0, sec=self.cell.soma)
                else:
                    for sec in self.cell.sections:
                        if sec.label != label:
                            continue
                        if sec.parent.label == 'Soma':
                            silent = h.distance(0, 0.0, sec=sec)
                            break
                relDistance = False
                if mech['distance'] == 'relative':
                    relDistance = True
                offset = mech['offset']
                linScale = mech['linScale']
                xOffset = mech['xOffset']
                width = mech['width']
                for sec in self.cell.structures[label]:
                    sec.insert(mechName)
                    for seg in sec:
                        paramStrings = []
                        for param in list(mech.keys()):
                            if param == 'spatial' or param == 'distance' or param == 'offset'\
                            or param == 'linScale' or param == 'xOffset' or param == 'width':
                                continue
                            dist = h.distance(seg.x, sec=sec)
                            if relDistance:
                                dist = dist / maxDist
                            rangeVarVal = mech[param] * (
                                offset + linScale / (1 + np.exp(
                                    (dist - xOffset) / width)))
                            s = param + '=' + str(rangeVarVal)
                            paramStrings.append(s)
                        for s in paramStrings:
                            s = '.'.join(('seg', mechName, s))
                            exec(s)

            elif mech.spatial == 'uniform_range':
                ''' spatially piece-wise constant distribution
                (constant between begin and end, constant scaled value
                outside of begin and end'''
                #                set origin to 0 of first branch with this label
                if label == 'Soma':
                    silent = h.distance(0, 0.0, sec=self.cell.soma)
                else:
                    for sec in self.cell.sections:
                        if sec.label != label:
                            continue
                        if sec.parent.label == 'Soma':
                            silent = h.distance(0, 0.0, sec=sec)
                            break
                begin = mech['begin']
                end = mech['end']
                outsideScale = mech['outsidescale']
                if 'outsidescale_sections' in list(mech.keys()):
                    outsideScale_sections = mech['outsidescale_sections']
                else:
                    outsideScale_sections = []
                for sec in self.cell.structures[label]:
                    secID = self.cell.sections.index(sec)
                    sec.insert(mechName)
                    for seg in sec:
                        paramStrings = []
                        for param in list(mech.keys()):
                            if param == 'spatial' or param == 'begin' or param == 'end'\
                            or param == 'outsidescale' or param == 'outsidescale_sections':
                                continue
                            dist = h.distance(seg.x, sec=sec)
                            if secID in outsideScale_sections:
                                # logger.info('setting section {} to outsidescale'.format(secID))
                                rangeVarVal = mech[param] * outsideScale
                            elif begin <= dist <= end:
                                rangeVarVal = mech[param]
                            else:
                                rangeVarVal = mech[param] * outsideScale
                            s = param + '=' + str(rangeVarVal)
                            paramStrings.append(s)
                        for s in paramStrings:
                            s = '.'.join(('seg', mechName, s))
                            exec(s)

            else:
                errstr = 'Invalid distribution of mechanisms: \"%s\"' % mech.spatial
                raise NotImplementedError(errstr)

    def update_range_mechanisms(self, label, updateMechName, mechs):
        '''Updates range mechanism :param:`updateMechName` in all structures named as :param:`label`.
        
        This method is essentially the same as insert_range_mechanisms, but does not
        insert mechanisms. Instead assumes they're already present.
        
        Used during parameter variations; e.g. for optimization and exploration of neuron models (see :mod:`biophysics_fitting`).
        
        Args:
            label (str): Label of the structure.
            updateMechName (str): Name of the mechanism to update.
            mechs (:class:`~single_cell_parser.parameters.NTParameterSet`): Range mechanisms. Must contain the key ``spatial`` to define the spatial distribution. Possible values for spatial distributions are given in :func:`insert_range_mechanisms`.
            
        Raises:
            RuntimeError: If the structure has not been parsed from the :ref:`morphology_file_format` file yet.
            NotImplementedError: If the spatial distribution is not implemented.
        '''
        if self.cell is None:
            raise RuntimeError(
                'Trying to insert membrane properties into empty morphology')

        mech = mechs[updateMechName]
        if mech.spatial == 'uniform':
            ''' spatially uniform distribution'''
            paramStrings = []
            for param in list(mech.keys()):
                if param == 'spatial':
                    continue
                s = param + '=' + str(mech[param])
                paramStrings.append(s)
            for sec in self.cell.structures[label]:
                for seg in sec:
                    present = 0
                    for mech in seg:
                        if mech.name() == updateMechName:
                            present = 1
                            break
                    if not present:
                        errstr = 'Trying to update non-existing mechanism %s in section %s' % (
                            updateMechName, sec.name())
                        raise RuntimeError(errstr)
                    for s in paramStrings:
                        s = '.'.join(('seg', updateMechName, s))
                        exec(s)
        else:
            errstr = 'Invalid distribution of mechanisms: \"%s\"' % mech.spatial
            raise NotImplementedError(errstr)

    def _insert_ion_properties(self, label, ionParam):
        '''Inserts ion properties into all structures named as :param:`label`
        
        Args:
            label (str): Label of the structure.
            ionParam (:class:`~single_cell_parser.parameters.NTParameterSet`): Ion properties. See :ref:`cell_parameters_format` for an example.
        '''
        if self.cell is None:
            raise RuntimeError(
                'Trying to insert membrane properties into empty morphology')
        if label != 'Soma' and label not in self.cell.structures:
            errstr = 'Trying to insert membrane properties, but %s has not' % label\
                               +' yet been parsed'
            raise RuntimeError(errstr)
        elif label == 'Soma' and not self.cell.soma:
            errstr = 'Trying to insert membrane properties, but %s has not' % label\
                               +' yet been parsed'
            raise RuntimeError(errstr)

        propStrings = []
        for ion in list(ionParam.keys()):
            s = ion + '=' + str(ionParam[ion])
            propStrings.append(s)

        for sec in self.cell.structures[label]:
            for s in propStrings:
                exec('sec.' + s)

    def _add_spines(self, label, spineParam):
        '''Adds passive spines to the membrane.
    
        Spines are added according to spine parameters for individual (dendritic) structures
        by scaling :math:`C_m` and :math:`R_m` by :math:`F` and :math:`1/F` respectively, where
    
        .. math::
            
            F = 1 + \\frac{A_{spines}}{A_{dend}}
    
        Precise morphological effects of the spines are not considered, only their effect on membrane capacitance and resistance.
    
        See also:
            :cite:t:`Koch_Segev_1998`
        '''
        if self.cell is None:
            raise RuntimeError(
                'Trying to insert membrane properties into empty morphology')
        if label != 'Soma' and label not in self.cell.structures:
            errstr = 'Trying to insert membrane properties, but %s has not' % label\
                               +' yet been parsed'
            raise RuntimeError(errstr)
        elif label == 'Soma' and not self.cell.soma:
            errstr = 'Trying to insert membrane properties, but %s has not' % label\
                               +' yet been parsed'
            raise RuntimeError(errstr)

        spineDens = spineParam.density
        spineArea = spineParam.area

        for sec in self.cell.structures[label]:
            dendArea = sec.area
            addtlArea = spineArea * spineDens * sec.L
            F = 1.0 + addtlArea / dendArea
            sec.cm = sec.cm * F
            for seg in sec:
                seg.g_pas = seg.g_pas * F

    def _add_spines_ar(self, label, spineParam):
        '''Adds passive spines to anomalously rectifying membrane :cite:`Waters_Helmchen_2006`.
        
        Spines are added according to spine parameters for individual (dendritic) structures
        by scaling :math:`C_m` and :math:`R_{N,0}` by :math:`F` and :math:`1/F` respectively, where
        
        .. math::
            
            F = 1 + \\frac{A_{spines}}{A_{dend}}
            
        Precise morphological effects of the spines are not considered, only their effect on membrane capacitance and resistance. 
        '''
        if self.cell is None:
            raise RuntimeError(
                'Trying to insert membrane properties into empty morphology')
        if label != 'Soma' and label not in self.cell.structures:
            errstr = 'Trying to insert membrane properties, but %s has not' % label\
                               +' yet been parsed'
            raise RuntimeError(errstr)
        elif label == 'Soma' and not self.cell.soma:
            errstr = 'Trying to insert membrane properties, but %s has not' % label\
                               +' yet been parsed'
            raise RuntimeError(errstr)

        spineDens = spineParam.density
        spineArea = spineParam.area

        for sec in self.cell.structures[label]:
            dendArea = sec.area
            addtlArea = spineArea * spineDens * sec.L
            F = 1.0 + addtlArea / dendArea
            sec.cm = sec.cm * F
            for seg in sec:
                seg.g0_ar = seg.g0_ar * F
               # seg.c_ar = seg.c_ar*F*F  # quadratic term

    def insert_passive_membrane(self, label):
        r"""Set up a passive membrane with default values.
        
        Sets up the cell structure :param:`label` with a passive membrane that has the following properties:
        
        * :math:`R_a = 200 \Omega \cdot cm`
        * :math:`C_m = 0.75 \mu F/cm^2`
        * :math:`g_{pas} = 0.00025 S/cm^2`
        * :math:`E_{pas} = -60 mV`
        """
        if self.cell is None:
            raise RuntimeError('Trying to insert membrane properties into empty morphology')
        if label != 'Soma' and label not in self.cell.branches:
            errstr = 'Trying to insert membrane properties, but %s has not' % label\
                               +' yet been parsed'
            raise RuntimeError(errstr)
        elif label == 'Soma' and not self.cell.soma:
            errstr = 'Trying to insert membrane properties, but %s has not' % label\
                               +' yet been parsed'
            raise RuntimeError(errstr)

        for branch in self.cell.branches[label]:
            for sec in branch:
                sec.insert('pas')
                sec.Ra = 200.0
                sec.cm = 0.75
                for seg in sec:
                    seg.pas.g = 0.00025
                    seg.pas.e = -60.0

    def insert_hh_membrane(self, label):
        """Set up a Hodgkin-Huxley membrane with default values.
        
        Sets up the cell structure :param:`label` with a Hodgkin-Huxley membrane that has the following properties:
        
        - :math:`\\bar{g}_{L} = 0.0003 \\, S/cm^2`
        - :math:`E_{L} = -54.3 \\, mV`
        - Soma:
        
            - :math:`\\bar{g}_{Na} = 0.003 \\, S/cm^2`
            - :math:`\\bar{g}_{K} = 0.01 \\, S/cm^2`
            
        - Axon:
        
            - :math:`\\bar{g}_{Na} = 3.0 \\, S/cm^2`
            - :math:`\\bar{g}_{K} = 0.0 \\, S/cm^2`
            
        - Dendrite:
        
            - :math:`\\bar{g}_{Na} = 0.003 \\, S/cm^2`
            - :math:`\\bar{g}_{K} = 0.01 \\, S/cm^2`
        
        """
        if self.cell is None:
            raise RuntimeError(
                'Trying to insert membrane properties into empty morphology')
        if label not in self.cell.branches:
            errstr = 'Trying to insert membrane properties, but %s has not' % label\
                               +' yet been parsed'
            raise RuntimeError(errstr)

        for branch in self.cell.branches[label]:
            for sec in branch:
                sec.insert('hh')
                if label == 'Soma':
                    for seg in sec:
                        seg.hh.gnabar = 0.003
                        seg.hh.gkbar = 0.01
                        seg.hh.gl = 0.0003
                        seg.hh.el = -54.3
                elif label == 'Axon':
                    for seg in sec:
                        seg.hh.gnabar = 3.0
                        seg.hh.gkbar = 0.0
                        seg.hh.gl = 0.0003
                        seg.hh.el = -54.3
                else:
                    for seg in sec:
                        seg.hh.gnabar = 0.003
                        seg.hh.gkbar = 0.01
                        seg.hh.gl = 0.0003
                        seg.hh.el = -54.3

    def determine_nseg(self, f=100.0, full=False, max_seg_length=None):
        '''Determine the number of segments for each section according to the d-lambda rule.

        Args:
            f (float, optional): frequency used for determining discretization. Default is :math:`100.0 Hz`.
            full (bool, optional): Whether or not to use full spatial discretization (one segment per morphology point). Default is ``False``.
            max_seg_length (float, optional): Maximum segment length. Default is ``None``.
            
        Note:
            The d-lambda rule predicates the spatial grid on the AC length constant :math:`\\lambda_f`
            computed at a frequency :math:`f` that is high enough for transmembrane current to be primarily
            capacitive, yet still within the range of frequencies relevant to neuronal function.
            :cite:t:`hines2001neuron` suggested that the distance between adjacent nodes should be no larger than a
            user-specified fraction ("d-lambda") of :math:`\\lambda_{100}`, the length constant at 100 Hz. This
            frequency is high enough for signal propagation to be insensitive to shunting by ionic
            conductances, but it is not unreasonably high because the rise time τr of fast EPSPs and
            spikes is ~ 1 ms, which corresponds to a bandpass of :math:`1/\\tau \\, 2 \\, \\pi \\, r \\approx 400 Hz`.
            At frequencies where :math:`R_m` can be ignored, the attenuation of signal amplitude is
            described by
            
            .. math::
            
                \\log \\left| \\frac{V_0}{V_x} \\right| \\approx 2 x \\sqrt{\\frac{\\pi f R_a C_m}{d}}
        
            So the distance over which an e-fold attenuation occurs is
            
            .. math::
            
                \\lambda_f \\approx \\frac{1}{2} \\sqrt{\\frac{d}{\\pi f R_a C_m}}
        

        See also:
            :cite:t:`hines2001neuron` (Chapter 5).
        '''
        totalNSeg = 0
        maxL = 0.0
        avgL = 0.0
        maxLabel = ''
        for label in list(self.cell.branches.keys()):
            if label == 'AIS' or label == 'Myelin' or label == 'Node':
                for branch in self.cell.branches[label]:
                    for sec in branch:
                        sec.set_segments(sec.nseg)
                continue
            for branch in self.cell.branches[label]:
                for sec in branch:
                    if full:
                        sec.set_segments(sec.nrOfPts)
                        totalNSeg += sec.nrOfPts
                        tmpL = sec.L / sec.nrOfPts
                        avgL += sec.L
                        if tmpL > maxL:
                            maxL = tmpL
                            maxLabel = label
                    else:
                        d = sec.diamList[sec.nrOfPts // 2]
                        _lambda = 100000 * math.sqrt(d / (4 * np.pi * f * sec.Ra * sec.cm))
                        nrOfSegments = int(((sec.L /
                                             (0.1 * _lambda) + 0.5) // 2) * 2 +
                                           1)
                        if max_seg_length is not None:
                            tmpL = sec.L / nrOfSegments
                            if tmpL > max_seg_length:
                                nrOfSegments = int(
                                    np.ceil(
                                        float(sec.L) / float(max_seg_length)))
                        # nrOfSegments = 1 + 2*int(sec.L/40.0)
#                        # nrOfSegments = int(((sec.L/(0.05*_lambda) + 0.5)//2)*2 + 1)
                        sec.set_segments(nrOfSegments)
                        totalNSeg += nrOfSegments
                        tmpL = sec.L / nrOfSegments
                        avgL += sec.L
                        if tmpL > maxL:
                            maxL = tmpL
                            maxLabel = label

                    # logger.info sec.name()
                    # logger.info '\tnr of points: %d' % sec.nrOfPts
                    # logger.info '\tnr of segments: %d' % sec.nseg
        totalL = avgL
        avgL /= totalNSeg
        logger.debug(
            '    frequency used for determining discretization: {}'.format(f))
        logger.debug('    maximum segment length: {}'.format(max_seg_length))
        logger.debug('    Total number of compartments in model: %d' % totalNSeg)
        logger.debug('    Total length of model cell: %.2f' % totalL)
        logger.debug('    Average compartment length: %.2f' % avgL)
        logger.debug('    Maximum compartment (%s) length: %.2f' % (maxLabel, maxL))

    def _create_ais(self):
        '''Create axon hillock and AIS according to :cite:t:`Mainen_Joerges_Huguenard_Sejnowski_1995`
        
        .. deprecated:: 0.1.0
            This method is deprecated in favor of the more recent :func:`_create_ais_Hay2013`.
       
        Note:
            Connectivity is automatically taken care of, since this should only be called from :func:`spatialgraph_to_cell`.
        
        '''
        nseg = 11  # nr of segments for hillock/ais

        somaDiam = 2 * np.sqrt(h.area(0.5, sec=self.cell.soma) / (4 * np.pi))
        '''AIS'''
        #        pyramidal neurons
        #        aisDiam = 1.0 # [um]
        #        aisLength = 15.0 # [um]
        #        spiny stellates
        #        aisDiam = 0.75 # [um]
        aisDiam = somaDiam * 0.05  # [um]
        aisLength = 15.0  # [um]
        aisStep = aisLength / (nseg - 1)
        '''axon hillock'''
        #        pyramidal neurons
        #        hillBeginDiam = 4.0 # [um]
        #        hillLength = 10.0 # [um]
        #        hillTaper = -3.0/(nseg-1) # from 4mu to 1mu
        #        spiny stellates
        #        hillBeginDiam = 1.5 # [um]
        hillBeginDiam = 4 * aisDiam  # [um]
        hillLength = 10.0  # [um]
        hillTaper = (aisDiam - hillBeginDiam) / (nseg - 1)  # from 4mu to 1mu
        hillStep = hillLength / (nseg - 1)

        logger.info('Creating AIS')
        logger.debug('    soma diameter: %.2f' % somaDiam)
        logger.debug('    axon hillock diameter: %.2f' % hillBeginDiam)
        logger.debug('    initial segment diameter: %.2f' % aisDiam)
        '''myelin & nodes'''
        myelinSeg = 25  # nr of segments internode section
        #        myelinDiam = 1.5 # [um]
        myelinDiam = 1.5 * aisDiam  # [um]
        myelinLength = 100.0  # [um]
        myelinStep = myelinLength / (myelinSeg - 1)
        #        nodeDiam = 1.0 # [um]
        nodeDiam = aisDiam  # [um]
        nodeLength = 1.0  # [um]
        nodeSeg = 3
        nrOfNodes = 2

        zAxis = np.array([0, 0, 1])

        soma = self.cell.soma
        somaCenter = np.array(soma.pts[len(soma.pts) // 2])
        somaRadius = 0.5 * soma.diamList[len(soma.pts) // 2]
        somaID = 0
        for i in range(len(self.cell.sections)):
            sec = self.cell.sections[i]
            if sec.label == 'Soma':
                somaID = i
                break

        hillBegin = somaCenter - somaRadius * zAxis
        hill = [hillBegin - i * hillStep * zAxis for i in range(nseg)]
        hillDiameter = [hillBeginDiam + hillTaper * i for i in range(nseg)]
        aisBegin = hill[-1]
        ais = [aisBegin - i * aisStep * zAxis for i in range(nseg)]
        aisDiameter = [aisDiam for i in range(nseg)]

        hHill = PySection('axon_0', self.cell.id, 'AIS')
        hHill.set_3d_geometry(hill, hillDiameter)
        hHill.parentx = 0.5
        hHill.parentID = somaID
        hHill.nseg = nseg
        #        hHill.set_segments(nseg)
        self.cell.sections.append(hHill)

        hAis = PySection('axon_0_0', self.cell.id, 'AIS')
        hAis.set_3d_geometry(ais, aisDiameter)
        hAis.parentx = 1.0
        hAis.parentID = len(self.cell.sections) - 1
        hAis.nseg = nseg
        #        hAis.set_segments(nseg)
        self.cell.sections.append(hAis)

        myelinBegin = ais[-1]
        for i in range(nrOfNodes):
            myelin = [
                myelinBegin - j * myelinStep * zAxis for j in range(myelinSeg)
            ]
            myelinDiameter = [myelinDiam for j in range(myelinSeg)]
            nodeBegin = myelin[-1]
            node = [nodeBegin - j * nodeLength * zAxis for j in range(nodeSeg)]
            nodeDiameter = [nodeDiam for j in range(nodeSeg)]

            myelinStr = 'axon_0_0' + (2 * i + 1) * '_0'
            hMyelin = PySection(myelinStr, self.cell.id, 'Myelin')
            hMyelin.set_3d_geometry(myelin, myelinDiameter)
            hMyelin.parentx = 1.0
            hMyelin.parentID = len(self.cell.sections) - 1
            hMyelin.nseg = myelinSeg
            #            hMyelin.set_segments(myelinSeg)
            self.cell.sections.append(hMyelin)
            nodeStr = 'axon_0_0' + 2 * (i + 1) * '_0'
            hNode = PySection(nodeStr, self.cell.id, 'Node')
            hNode.set_3d_geometry(node, nodeDiameter)
            hNode.parentx = 1.0
            hNode.parentID = len(self.cell.sections) - 1
            hNode.nseg = nodeSeg
            #            hNode.set_segments(nodeSeg)
            self.cell.sections.append(hNode)

            myelinBegin = node[-1]

    def _create_ais_Hay2013(self):
        r'''Create axon hillock and AIS according to :cite:t:`Hay_Schuermann_Markram_Segev_2013`
            
        This method creates a straight axon hillock, AIS and myelinated axon along the z-axis starting from the bottom of the soma.
        If the morphology already contains an axon, this axon is disconnected from the soma and left unused.
        The dimensions of the axon hillock, AIS and myelin are as described in :cite:t:`Hay_Schuermann_Markram_Segev_2013`, but repeated
        here for completeness:
        
        - Axon hillock:
            - Length: 20 :math:`\mu m`
            - Diameter tapering from 3 :math:`\mu m` (at soma) to 1.75 :math:`\mu m` (at AIS)
        - Axon Initial Segment (AIS):
            - Length: 30 :math:`\mu m`
            - Diameter tapering from 1.75 :math:`\mu m` (at hillock) to 1.0 :math:`\mu m` (at myelin)
        - Myelinated axon:
            - Length: 1000 :math:`\mu m`
        
        The amount of segments for the axon hillock, AIS and myelin is **not** determined using d-lambda segmentation.
        Instead, they are set to fixed values to ensure sufficient spatial discretization of these important structures:
        
        - Axon hillock: 1 + 2 segments per 10 :math:`\mu m`, i.e., 5 segments for a length of 20 :math:`\mu m`
        - AIS: 1 + 2 segments per 10 :math:`\mu m`, i.e., 7 segments for a length of 30 :math:`\mu m`
        - Myelinated axon: 1 + 2 segments per 100 :math:`\mu m`, i.e., 21 segments for a length of 1000 :math:`\mu m`
        
        Note:
            Connectivity is automatically taken care of since this should only be called from :func:`spatialgraph_to_cell`
        '''
        
        '''myelin'''
        myelinDiam = 1.0  # [um]
        myelinLength = 1000.0  # [um]
        myelinSeg = 1 + 2 * int(myelinLength / 100.0)
        myelinStep = myelinLength / (myelinSeg - 1)
        '''AIS'''
        aisDiam = 1.75  # [um]
        aisLength = 30.0  # [um]
        aisSeg = 1 + 2 * int(aisLength / 10.0)
        aisTaper = (myelinDiam - aisDiam) / (aisSeg - 1)
        aisStep = aisLength / (aisSeg - 1)
        '''axon hillock'''
        hillBeginDiam = 3  # [um]
        hillLength = 20.0  # [um]
        hillSeg = 1 + 2 * int(hillLength / 10.0)
        hillTaper = (aisDiam - hillBeginDiam) / (hillSeg - 1)
        hillStep = hillLength / (hillSeg - 1)
        #        '''AIS'''
        #        aisDiam = 1.0 # [um]
        #        aisLength = 30.0 # [um]
        #        aisSeg = 1 + 2*int(aisLength/10.0)
        #        aisTaper = (myelinDiam-aisDiam)/(aisSeg-1)
        #        aisStep = aisLength/(aisSeg-1)
        #        '''axon hillock'''
        #        hillBeginDiam = 1.0 # [um]
        #        hillLength = 30.0 # [um]
        #        hillSeg = 1 + 2*int(hillLength/10.0)
        #        hillTaper = (aisDiam-hillBeginDiam)/(hillSeg-1)
        #        hillStep = hillLength/(hillSeg-1)

        logger.info('Creating AIS')
        logger.debug('    axon hillock diameter: {:.2f}'.format(hillBeginDiam))
        logger.debug('    initial segment diameter: {:.2f}'.format(aisDiam))
        logger.debug('    myelin diameter: {:.2f}'.format(myelinDiam))

        zAxis = np.array([0, 0, 1])

        soma = self.cell.soma
        somaCenter = np.array(soma.pts[len(soma.pts) // 2])
        somaRadius = 0.5 * soma.diamList[len(soma.pts) // 2]
        somaID = 0
        for i in range(len(self.cell.sections)):
            sec = self.cell.sections[i]
            if sec.label == 'Soma':
                somaID = i
                break

        hillBegin = somaCenter - somaRadius * zAxis
        hill = [hillBegin - i * hillStep * zAxis for i in range(hillSeg)]
        hillDiameter = [hillBeginDiam + hillTaper * i for i in range(hillSeg)]

        aisBegin = hill[-1]
        ais = [aisBegin - i * aisStep * zAxis for i in range(aisSeg)]
        aisDiameter = [aisDiam + aisTaper * i for i in range(aisSeg)]

        myelinBegin = ais[-1]
        myelin = [
            myelinBegin - j * myelinStep * zAxis for j in range(myelinSeg)
        ]
        myelinDiameter = [myelinDiam for j in range(myelinSeg)]

        hHill = PySection('axon_0', self.cell.id, 'AIS')
        hHill.set_3d_geometry(hill, hillDiameter)
        hHill.parentx = 0.5
        hHill.parentID = somaID
        hHill.nseg = hillSeg
        self.cell.sections.append(hHill)

        hAis = PySection('axon_0_0', self.cell.id, 'AIS')
        hAis.set_3d_geometry(ais, aisDiameter)
        hAis.parentx = 1.0
        hAis.parentID = len(self.cell.sections) - 1
        hAis.nseg = aisSeg
        self.cell.sections.append(hAis)

        myelinStr = 'axon_0_0_0'
        hMyelin = PySection(myelinStr, self.cell.id, 'Myelin')
        hMyelin.set_3d_geometry(myelin, myelinDiameter)
        hMyelin.parentx = 1.0
        hMyelin.parentID = len(self.cell.sections) - 1
        hMyelin.nseg = myelinSeg
        self.cell.sections.append(hMyelin)

    def _create_ais_bluepyopt(self):
        r'''Create a two-section axon stub (AIS) as done by bluepyopt.

        Replicates ``bluepyopt.ephys.morphologies.NrnFileMorphology.replace_axon``, which replaces the axon
        of a morphology by two straight, unbranched sections.
        The sections are placed along the z-axis starting from the bottom of the soma, as in :meth:`_create_ais_Hay2013`:

        - ``axon_0``: connected to the soma. Length: 30 :math:`\mu m`, uniform diameter :math:`D_1`, 1 segment.
        - ``axon_0_0``: connected to the end of ``axon_0``. Length: 30 :math:`\mu m`, uniform diameter :math:`D_2`, 1 segment.

        Both sections are labelled ``"AIS"``, so they receive the parameters of the ``"AIS"`` key in the :ref:`cell_parameters_format`
        file, i.e. what bluepyopt calls the ``axonal`` parameters. No myelin is created.
        The diameters are taken from the axon in the morphology file, as described in :meth:`_get_bluepyopt_ais_diameters`.

        Note:
            bluepyopt connects the stub to the end of the soma (:math:`x=1`).
            Here, it is connected to the soma center (:math:`x=0.5`), as the AIS in :meth:`_create_ais_Hay2013`.
        '''
        aisLength = 30.0  # [um]
        aisSeg = 1
        aisDiameters = self._get_bluepyopt_ais_diameters()

        logger.info('Creating bluepyopt AIS')
        logger.debug('    AIS diameters: {:.3f}, {:.3f}'.format(*aisDiameters))

        zAxis = np.array([0, 0, 1])

        soma = self.cell.soma
        somaCenter = np.array(soma.pts[len(soma.pts) // 2])
        somaRadius = 0.5 * soma.diamList[len(soma.pts) // 2]
        somaID = 0
        for i in range(len(self.cell.sections)):
            sec = self.cell.sections[i]
            if sec.label == 'Soma':
                somaID = i
                break

        aisBegin = somaCenter - somaRadius * zAxis
        parentID = somaID
        parentx = 0.5
        for aisName, aisDiam in zip(['axon_0', 'axon_0_0'], aisDiameters):
            ais = [aisBegin, aisBegin - aisLength * zAxis]
            hAis = PySection(aisName, self.cell.id, 'AIS')
            hAis.set_3d_geometry(ais, [aisDiam, aisDiam])
            hAis.parentx = parentx
            hAis.parentID = parentID
            hAis.nseg = aisSeg
            self.cell.sections.append(hAis)
            aisBegin = ais[-1]
            parentID = len(self.cell.sections) - 1
            parentx = 1.0

    def _get_bluepyopt_ais_diameters(self):
        r'''Get the diameters of the bluepyopt axon stub from the axon in the morphology file.

        The morphology file is read a second time, keeping the axon (label ``"Axon"``) that :meth:`spatialgraph_to_cell` skips.
        As in ``bluepyopt.ephys.morphologies.NrnFileMorphology.replace_axon``, the diameters :math:`D_1, D_2` of the two
        stub sections (see :meth:`_create_ais_bluepyopt`) are:

        - :math:`D_1`: the diameter of the first axonal section.
        - :math:`D_2`: the diameter of the first axonal section whose midpoint has a path distance :math:`> 60 \mu m`
          from the soma center, or :math:`D_1` if there is no such section.
        - Without axonal sections: :math:`D_1 = D_2 = 1 \mu m`.

        Approximations compared to bluepyopt, exact for axons of uniform diameter:

        - The diameter of a section is the mean of the diameters of its 3D points. bluepyopt uses NEURON's ``sec.diam``,
          the interpolated diameter of the segment at :math:`x=0.5`.
        - Path distances are computed from the 3D points of the sections as read, and children are assumed to connect
          to the end of their parent (to the center for the soma).

        Returns:
            list: The diameters :math:`[D_1, D_2]` in :math:`\mu m`.
        '''
        edges = read_morphology(fn=self.path)
        distanceToEnd = {}
        axonDiamsAndMidpointDistances = []
        for edgeID, edge in enumerate(edges):
            if edge.label != 'Axon':
                continue
            length = np.sum(np.linalg.norm(np.diff(np.array(edge.edgePts), axis=0), axis=1))
            distanceToStart = distanceToEnd.get(edge.parentID, 0.0)
            distanceToEnd[edgeID] = distanceToStart + length
            axonDiamsAndMidpointDistances.append((np.mean(edge.diameterList), distanceToStart + 0.5 * length))
        if not axonDiamsAndMidpointDistances:
            return [1.0, 1.0]
        firstAxonDiam = axonDiamsAndMidpointDistances[0][0]
        distalAxonDiam = next(
            (diam for diam, midpointDistance in axonDiamsAndMidpointDistances if midpointDistance > 60.0),
            firstAxonDiam)
        return [float(firstAxonDiam), float(distalAxonDiam)]

    def rieke_spines(self, parameters):
        """Add spines with morphological features to the neuron.
        
        .. deprecated:: 0.1.0
            Including specific morphological features of spines made it impossible to find a neuron model for as long as we tried this
            project.
            Instead we scale the membrane capacitance and resistance of the dendritic structures (see :func:`_add_spines`).
            
        Args:
            parameters (:class:`~single_cell_parser.parameters.NTParameterSetameterSet`): Parameters for spine morphology. See :ref:`cell_parameters_format` for an example.
        
        :skip-doc:
        """
        spineneckDiam = parameters.spatialgraph_modify_functions.rieke_spines.spine_morphology.spineneckDiam
        spineneckLength = parameters.spatialgraph_modify_functions.rieke_spines.spine_morphology.spineneckLength

        spineheadDiam = parameters.spatialgraph_modify_functions.rieke_spines.spine_morphology.spineheadDiam
        spineheadLength = parameters.spatialgraph_modify_functions.rieke_spines.spine_morphology.spineheadLength

        logger.info("Creating dendritic spines:")
        logger.info(("    spine neck length: {}".format(spineneckLength)))
        logger.info(("    spine neck diameter: {}".format(spineneckDiam)))
        logger.info(("    spine head length: {}".format(spineheadLength)))
        logger.info(("    spine head diameter: {}".format(spineheadDiam)))

        from config.user.cell_types import EXCITATORY
        excitatory = EXCITATORY.extend("GENERIC")

        def get_closest(lst, target):
            lst = np.asarray(lst)
            idx = (np.abs(lst - target)).argmin()
            return idx, lst[idx]

        synFile = parameters.spatialgraph_modify_functions.rieke_spines.syn_filepath

        with open(synFile, "r") as synapse_file:
            file_data = synapse_file.readlines()

        for n, line in enumerate(file_data):
            if n > 3:  # line 5 is first line containing data
                line_split = line.split("\t")

                if (line_split[0].split("_"))[0] in excitatory:

                    hSpineNeck = PySection(name="spine_neck",
                                           cell=self.cell.id,
                                           label="SpineNeck")
                    hSpineNeck.nseg = 1
                    self.cell.sections.append(hSpineNeck)

                    hSpineHead = PySection(name="spine_head",
                                           cell=self.cell.id,
                                           label="SpineHead")
                    hSpineHead.nseg = 1
                    self.cell.sections.append(hSpineHead)

                    # 3d geometry for spine neck
                    section = self.cell.sections[int(line_split[1])]

                    idx, closest_rel_pt = get_closest(section.relPts,
                                                      float(line_split[2]))
                    spine_neck_start = section.pts[idx]

                    spine_neck_end = [
                        spine_neck_start[0], spine_neck_start[1],
                        spine_neck_start[2] + spineneckLength
                    ]

                    points_neck = [spine_neck_start, spine_neck_end]
                    diameters_neck = [spineneckDiam, spineneckDiam]

                    hSpineNeck.set_3d_geometry(points_neck, diameters_neck)
                    hSpineNeck.parentx = closest_rel_pt
                    hSpineNeck.parentID = int(line_split[1])

                    # 3d geometry for spine head
                    spine_head_start = spine_neck_end
                    spine_head_end = [
                        spine_head_start[0], spine_head_start[1],
                        spine_head_start[2] + spineheadLength
                    ]

                    points_head = [spine_head_start, spine_head_end]
                    diameters_head = [spineheadDiam, spineheadDiam]

                    hSpineHead.set_3d_geometry(points_head, diameters_head)
                    hSpineHead.parentx = 1.0
                    hSpineHead.parentID = self.cell.sections.index(hSpineNeck)
