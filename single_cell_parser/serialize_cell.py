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

'''Convert a :class:`~single_cell_parser.cell.Cell` object to a serializable object and vice versa.
'''
from __future__ import absolute_import
import numpy as np
import pandas as pd
from data_base.utils import silence_stdout
from data_base.dbopen import dbopen
from .cell_parser import CellParser
from . import NTParameterSet

__author__  = 'Arco Bast'
__date__    = '2016/2017'

def convert_hoc_array_to_np_array(hoc_array):
    '''Convert hoc array to list of lists
    
    Args:
        hoc_array: hoc array
        
    Returns:
        list: list of lists
    '''
    return [np.array(x) for x in hoc_array]


def convert_dict_of_hoc_arrays_to_dict_of_np_arrays(hoc_array_dict):
    '''Convert dictionary of hoc arrays to dictionary of list of lists'''
    out = {}
    for name in hoc_array_dict:
        out[name] = convert_hoc_array_to_np_array(hoc_array_dict[name])
    return out


def cell_to_serializable_object(cell):
    '''Convert a :class:`~single_cell_parser.cell.Cell` object to a dict, so that it can be serialized.

    Useful for parallellization using e.g. Dask or Joblib.
    
    The serialized object contains the following information:
    
    - tVec: time vector
    - parameters: dictionary of parameters
    - allPoints: point coordinates fo the cell
    - sections: list of dictionaries containing the following information for each section:
        - recVList: membrane potential
        - recordVars: dictionary of hoc arrays
        - label: label of the section
        - sec_id: ID of the section
        - parent_id: ID of the parent section
    - synapses: dictionary of synapse populations, each containing a list of synapses with the following information:
        - preCell: dictionary containing the spike times of the presynaptic cell
        - coordinates: coordinates of the synapse
    - hoc/swc: Morphology file content

    Args:
        cell (:class:`~single_cell_parser.cell.Cell`): cell object

    Returns:
        dict: serializable cell object
    '''
    out = {}
    out['sections'] = []
    out['tVec'] = np.array(cell.tVec)
    out['parameters'] = cell.parameters
    # out['allPoints'] = cell.allPoints
    for lv, sec in enumerate(cell.sections):
        dummy = {}
        dummy['recVList'] = convert_hoc_array_to_np_array(sec.recVList)
        dummy['recordVars'] = convert_dict_of_hoc_arrays_to_dict_of_np_arrays(
            sec.recordVars)
        dummy['label'] = sec.label
        dummy['sec_id'] = lv
        dummy['parent_id'] = [
            lv_ for lv_, s in enumerate(cell.sections) if s == sec.parent
        ][0] if sec.parent is not None else None
        out['sections'].append(dummy)

    out['synapses'] = {}
    # TODO: THe Synapse class can likely be parallellized (see scp.synapse)
    # But do we need all the information?
    for population in cell.synapses.keys():
        dummy_population = []  # synapses that belong to this population
        for synapse in cell.synapses[population]:
            dummy_synapse = {}
            dummy_synapse["preCell"] = {
                "spikeTimes": synapse.preCell.spikeTimes
            }
            dummy_synapse["coordinates"] = synapse.coordinates
            # TODO other synapse attributes
            dummy_population.append(dummy_synapse)
        out['synapses'][population] = dummy_population

    if cell.hoc_path is not None:
        with dbopen(cell.hoc_path) as f:
            out['hoc'] = f.read()
    elif cell.swc_path is not None:
        with dbopen(cell.path) as f:
            out['swc'] = f.read()
    return out


from data_base.utils import mkdtemp
import os


def restore_cell_from_serializable_object(sc):
    """Restore a :class:`~single_cell_parser.cell.Cell` object from a serializable object.
    
    Args:
        sc (dict): serializable object
        
    Returns:
        :class:`~single_cell_parser.cell.Cell`: cell object
    """
    # create morphology file
    with mkdtemp() as tempdir:
        if 'hoc' in sc.keys():
            morph_fn = os.path.join(tempdir, 'morphology.hoc')
            with dbopen(morph_fn, 'w') as hoc_file:
                hoc_file.write(sc['hoc'])
        elif "swc" in sc.keys():
            morph_fn = os.path.join(tempdir, 'morphology.swc')
            with dbopen(morph_fn, 'w') as swc_file:
                swc_file.write(sc['swc'])


        else: raise NotImplementedError("The morphology file format must be in: [.swc, .hoc]")

        ##############################
        # the following code has to be kept up to date with the
        # single_cell_parser.create_cell method
        ##############################

        axon = False
        if 'AIS' in set([sec['label'] for sec in sc['sections']]):
            axon = True
        axon_replacement_type = sc['parameters'].get('axon_replacement_type', 'hay2013')

        parser = CellParser(morph_fn)
        with silence_stdout:
            # we do not scale! maybe trigger a warning?
            # or better deprecate the scale apical function?
            parser.spatialgraph_to_cell(
                NTParameterSet(sc['parameters']),
                axon,
                scaleFunc=None,
                axon_replacement_type=axon_replacement_type
                )

            # the following is needed to assure that the reconstructed cell
            # has an equal amount of segments compared to the original cell
            parser.set_up_biophysics(
                NTParameterSet(sc['parameters']),
                full = sc.get('allPoints', False)
                )

        ##############################
        # end of code from single_cell_parser.create_cell
        ##############################

    cell = parser.cell
    cell.tVec = sc['tVec']
    for outdict, sec in zip(sc['sections'], cell.sections):
        for name in outdict:
            setattr(sec, name, outdict[name])
    return cell


def save_cell_to_file(path, cell):
    """Save a :class:`~single_cell_parser.cell.Cell` object to a file in .pickle format.
    
    Args:
        path (str): path to file
        cell (:class:`~single_cell_parser.cell.Cell`): cell object
        
    Returns:
        None. Writes out the cell object to :param:`path` in .pickle format.
    """
    sc = cell_to_serializable_object(cell)
    pd.Series([sc]).to_pickle(path)


def load_cell_from_file(path):
    """Load a :class:`~single_cell_parser.cell.Cell` object from a file in .pickle format.
    
    Args:
        path (str): path to .pickle file
        
    Returns:
        :class:`~single_cell_parser.cell.Cell`: cell object
    """
    pds = pd.read_pickle(path)
    sc = pds[0]
    return restore_cell_from_serializable_object(sc)
