#!/usr/bin/env python3
"""Align NetCDF entity dimensions, preserving raw values and attributes."""
import argparse
from pathlib import Path
import shutil

import netCDF4
import numpy as np


def id_order(candidate, reference, dimension, identifier):
    values = []
    for label, dataset in (('candidate', candidate), ('baseline', reference)):
        var = dataset.variables.get(identifier)
        if var is None or var.dimensions != (dimension,) or var.dtype.kind not in 'iu':
            raise ValueError(f'{label} must have integer {identifier}({dimension}).')
        var.set_auto_scale(False)
        ids = var[:]
        if np.ma.getmaskarray(ids).any():
            raise ValueError(f'{label} has missing {identifier} values.')
        ids = np.asarray(ids)
        order = np.argsort(ids)
        sorted_ids = ids[order]
        if np.any(sorted_ids[1:] == sorted_ids[:-1]):
            raise ValueError(f'{label} has duplicate {identifier} values.')
        values.append((order, sorted_ids))
    (candidate_order, candidate_ids), (reference_order, reference_ids) = values
    if not np.array_equal(candidate_ids, reference_ids):
        raise ValueError(f'Candidate and baseline have different {identifier} sets.')
    if np.array_equal(candidate_order, reference_order):
        return None
    permutation = np.empty_like(candidate_order)
    permutation[reference_order] = candidate_order
    return permutation


def write_reordered(source, output_path, permutations):
    if source.groups:
        raise ValueError('NetCDF groups are not supported for reordering.')
    source.set_auto_maskandscale(False)
    source.set_auto_chartostring(False)
    with netCDF4.Dataset(output_path, 'w', format=source.data_model, clobber=False) as output:
        for name, dimension in source.dimensions.items():
            output.createDimension(name, None if dimension.isunlimited() else len(dimension))
        output.setncatts({name: source.getncattr(name) for name in source.ncattrs()})
        for name, var in source.variables.items():
            attrs = {key: var.getncattr(key) for key in var.ncattrs()}
            target = output.createVariable(name, var.datatype, var.dimensions, fill_value=attrs.pop('_FillValue', False))
            target.setncatts(attrs)
            target.set_auto_maskandscale(False)
            target.set_auto_chartostring(False)
            time_axis = var.dimensions.index('time') if 'time' in var.dimensions and 'time' not in permutations else None
            axes = [(axis, permutations[dim]) for axis, dim in enumerate(var.dimensions) if dim in permutations]
            # Read one time record at a time so large history variables need one spatial field in memory.
            for index in range(var.shape[time_axis] if time_axis is not None else 1):
                selection = [slice(None)] * var.ndim
                if time_axis is not None:
                    selection[time_axis] = slice(index, index + 1)
                selection = tuple(selection)
                data = var[selection]
                for axis, order in axes:
                    data = np.take(data, order, axis=axis)
                target[selection] = data


def reorder(candidate_path, reference_path, output_path, identifiers):
    """Return changed dimensions and write a file only when reordering is needed."""
    with netCDF4.Dataset(candidate_path) as candidate, netCDF4.Dataset(reference_path) as reference:
        permutations = {}
        for dimension, identifier in identifiers.items():
            order = id_order(candidate, reference, dimension, identifier)
            if order is not None:
                permutations[dimension] = order
        if permutations:
            write_reordered(candidate, output_path, permutations)
        return list(permutations)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('nc1', type=Path, help='Candidate NetCDF file.')
    parser.add_argument('nc2', type=Path, help='Reference NetCDF file.')
    parser.add_argument('var', nargs='?', help='ID variable for single-dimension reordering.')
    parser.add_argument('dim', nargs='?', help='Dimension for single-dimension reordering.')
    parser.add_argument('--output', type=Path, help='Destination. Defaults to NC1 with a .reorder.nc suffix.')
    args = parser.parse_args()
    if bool(args.var) != bool(args.dim):
        parser.error('Supply both a variable and a dimension for single-dimension reordering.')
    output = args.output or args.nc1.with_suffix('.reorder.nc')
    if output.exists():
        parser.error(f'Output already exists: {output}')
    identifiers = {args.dim: args.var} if args.dim else {'seg': 'reachID', 'hru': 'basinID'}
    try:
        if not reorder(args.nc1, args.nc2, output, identifiers):
            with args.nc1.open('rb') as source, output.open('xb') as target:
                shutil.copyfileobj(source, target)
    except (OSError, RuntimeError, ValueError) as error:
        parser.exit(2, f'ERROR: {error}\n')


if __name__ == '__main__':
    main()
