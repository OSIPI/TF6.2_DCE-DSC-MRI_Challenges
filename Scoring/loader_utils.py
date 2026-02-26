#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
NIfTI loading utilities for challenge scoring.

Created for modularization of challengeScoring.py
"""

import numpy as np
import nibabel as nib


def load_nifti_array(pathname):
    """
    Load NIfTI file and return as numpy array.
    
    Args:
        pathname (str): Path to NIfTI file
        
    Returns:
        numpy.ndarray: Array data from NIfTI file (float32)
        
    Raises:
        ValueError: If file loading fails or file is invalid
    """
    try:
        nifti_file = nib.load(pathname)  # load nifti file
        nifti_data = nifti_file.dataobj  # extract array data from nifti file
        nifti_array = np.array(nifti_data, dtype=np.float32)  # convert nifti data into numpy array
        
        return nifti_array
    except Exception as e:
        raise ValueError(f"Failed to load NIfTI file '{pathname}': {str(e)}")
