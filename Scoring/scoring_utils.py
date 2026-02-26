#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Scoring utilities for challenge evaluation.

Created for modularization of challengeScoring.py
"""

import numpy as np


def coefficient_of_variation(mean_v1, mean_v2):
    """
    Calculate coefficient of variation between two mean values.
    
    Args:
        mean_v1: First mean value
        mean_v2: Second mean value
        
    Returns:
        float: Coefficient of variation (std/mean), or 0 if mean is 0
    """
    mean = np.mean((mean_v1, mean_v2))
    if mean == 0:
        return 0
    stdev = np.std((mean_v1, mean_v2))
    return stdev / mean
