#!/usr/bin/env python

import unittest
import os
import shutil
import tempfile
import logging
import numpy as np
from scipy.io import netcdf_file
from scipy.special import ellipk, ellipe
from mpi4py import MPI
import vmec

logger = logging.getLogger('[{}]'.format(MPI.COMM_WORLD.Get_rank()) + __name__)
logging.basicConfig(level=logging.INFO)

ictrl = np.zeros(5, dtype=np.int32)
verbose = True
reset_file = ''

# Flags used by runvmec():
restart_flag = 1
readin_flag = 2
timestep_flag = 4
output_flag = 8
cleanup_flag = 16
reset_jacdt_flag = 32

fcomm = MPI.COMM_WORLD.py2f()

filename = os.path.join(os.path.dirname(__file__), 'input.li383_low_res')

MU0 = 4.0e-7 * np.pi

# A small free-boundary tokamak held by a toroidal field and two
# poloidal-field loops. The vacuum field is analytic, so the only grid
# dependence of the result is the interpolation of the mgrid tables.
INPUT = """&INDATA
  LFREEB = T  MGRID_FILE = '{mgrid}'
  EXTCUR(1) = 1.7E+07  EXTCUR(2) = -1.7E+05
  DELT = 0.9  TCON0 = 2.0  NFP = 1  MPOL = 6  NTOR = 0  NTHETA = 24
  NS_ARRAY = 16 31  FTOL_ARRAY = 1.0E-30 1.0E-12  NITER_ARRAY = 1000 4000
  NSTEP = 200  NVACSKIP = 3  GAMMA = 0.0
  PHIEDGE = 1.2  NCURR = 1  CURTOR = 4.0E+05
  AC = 1.0 -1.0  AM = 2.0E+04 -2.0E+04
  RAXIS_CC = 1.75  ZAXIS_CS = 0.0
  RBC(0,0) = 1.7  ZBS(0,0) = 0.0
  RBC(0,1) = 0.45  ZBS(0,1) = 0.5
/
"""


def loop_field(R, Z, a, zc):
    """Field (B_R, B_Z) of a circular loop of radius a at height zc, per ampere."""
    dz = Z - zc
    den = (a + R)**2 + dz**2
    m = 4 * a * R / den
    K, E = ellipk(m), ellipe(m)
    c = MU0 / (2 * np.pi) / np.sqrt(den)
    br = c * dz / R * (-K + (a**2 + R**2 + dz**2) / ((a - R)**2 + dz**2) * E)
    bz = c * (K + (a**2 - R**2 - dz**2) / ((a - R)**2 + dz**2) * E)
    return br, bz


def write_mgrid(path, nr, nz, rmin=1.0, rmax=2.6, zmin=-0.9, zmax=0.9):
    """Scaled-mode mgrid with a 1/R toroidal field and a pair of PF loops."""
    R, Z = np.meshgrid(np.linspace(rmin, rmax, nr), np.linspace(zmin, zmax, nz))
    zero = np.zeros_like(R)
    br1, bz1 = loop_field(R, Z, 2.8, 0.8)
    br2, bz2 = loop_field(R, Z, 2.8, -0.8)
    groups = [(zero, MU0 / (2 * np.pi * R), zero), (br1 + br2, zero, bz1 + bz2)]
    f = netcdf_file(path, 'w')
    f.createDimension('stringsize', 30)
    f.createDimension('external_coil_groups', len(groups))
    f.createDimension('dim_00001', 1)
    f.createDimension('external_coils', len(groups))
    f.createDimension('rad', nr)
    f.createDimension('zee', nz)
    f.createDimension('phi', 1)
    for name, value in (('ir', nr), ('jz', nz), ('kp', 1), ('nfp', 1),
                        ('nextcur', len(groups))):
        f.createVariable(name, 'i', ())[()] = value
    for name, value in (('rmin', rmin), ('zmin', zmin), ('rmax', rmax),
                        ('zmax', zmax)):
        f.createVariable(name, 'd', ())[()] = value
    labels = f.createVariable('coil_group', 'c',
                              ('external_coil_groups', 'stringsize'))
    for i, name in enumerate(('tf', 'pf')):
        labels[i, :] = np.array(list(name.ljust(30)), dtype='S1')
    f.createVariable('mgrid_mode', 'c', ('dim_00001',))[:] = np.array([b'S'])
    f.createVariable('raw_coil_cur', 'd', ('external_coils',))[:] = 1.0
    for i, fields in enumerate(groups):
        for comp, value in zip(('br', 'bp', 'bz'), fields):
            var = f.createVariable('{}_{:03d}'.format(comp, i + 1), 'd',
                                   ('phi', 'zee', 'rad'))
            var[:] = value[None]
    f.close()


def run_free_boundary(ext, nr, nz):
    """Solve the tokamak of INPUT on an nr x nz mgrid in a temporary directory."""
    comm = MPI.COMM_WORLD
    cwd = os.getcwd()
    tmp = comm.bcast(tempfile.mkdtemp() if comm.Get_rank() == 0 else None)
    os.chdir(tmp)
    try:
        if comm.Get_rank() == 0:
            write_mgrid('mgrid_{}.nc'.format(ext), nr, nz)
            with open('input.' + ext, 'w') as f:
                f.write(INPUT.format(mgrid='mgrid_{}.nc'.format(ext)))
        comm.Barrier()
        ictrl[:] = 0
        ictrl[0] = restart_flag + readin_flag + timestep_flag + output_flag
        vmec.runvmec(ictrl, 'input.' + ext, False, fcomm, reset_file)
        ier = ictrl[1]
        comm.Barrier()
        f = netcdf_file('wout_{}.nc'.format(ext), mmap=False)
        raxis = np.atleast_1d(f.variables['raxis_cc'][()])[0]
        volume = f.variables['volume_p'][()]
        f.close()
        vmec.cleanup(True)
    finally:
        os.chdir(cwd)
        comm.Barrier()
        if comm.Get_rank() == 0:
            shutil.rmtree(tmp)
    logger.info('{}: raxis = {}, volume = {}'.format(ext, raxis, volume))
    return ier, raxis, volume


class SimpleTests(unittest.TestCase):

    def test_read_input(self):
        """
        Try reading a VMEC input file.
        """
        ictrl[:] = 0
        ictrl[0] = restart_flag + readin_flag
        logger.info("Calling runvmec. ictrl={} comm={}".format(ictrl, fcomm))
        vmec.runvmec(ictrl, filename, verbose, fcomm, reset_file)

        self.assertEqual(ictrl[1], 0)

        self.assertEqual(vmec.vmec_input.nfp, 3)
        self.assertEqual(vmec.vmec_input.mpol, 4)
        self.assertEqual(vmec.vmec_input.ntor, 3)
        self.assertTrue(vmec.vmec_input.lwouttxt)
        logger.info('rbc.shape: {}'.format(vmec.vmec_input.rbc.shape))
        logger.info('rbc: {}'.format(vmec.vmec_input.rbc[101:103, 0:4]))

        # n = 0, m = 0:
        self.assertAlmostEqual(vmec.vmec_input.rbc[101,0], 1.3782)

        # n = 0, m = 1:
        self.assertAlmostEqual(vmec.vmec_input.zbs[101,1], 4.6465E-01)

        # n = 1, m = 1:
        self.assertAlmostEqual(vmec.vmec_input.zbs[102,1], 1.6516E-01)

        logger.info("About to cleanup(False)")
        vmec.cleanup(False)

        
    def test_run_read(self):
        """
        Try running VMEC, then reading in the output.
        """
        ictrl[:] = 0
        ictrl[0] = 1 + 2 + 4 + 8
        vmec.runvmec(ictrl, filename, verbose, fcomm, reset_file)

        self.assertEqual(ictrl[1], 11)

        self.assertEqual(vmec.vmec_input.nfp, 3)
        self.assertEqual(vmec.vmec_input.mpol, 4)
        self.assertEqual(vmec.vmec_input.ntor, 3)
        logger.info('rbc.shape: {}'.format(vmec.vmec_input.rbc.shape))
        logger.info('rbc: {}'.format(vmec.vmec_input.rbc[101:103, 0:4]))

        # n = 0, m = 0:
        self.assertAlmostEqual(vmec.vmec_input.rbc[101,0], 1.3782)

        # n = 0, m = 1:
        self.assertAlmostEqual(vmec.vmec_input.zbs[101,1], 4.6465E-01)

        # n = 1, m = 1:
        self.assertAlmostEqual(vmec.vmec_input.zbs[102,1], 1.6516E-01)

        # Before trying to read the wout file, make sure master is
        # done writing it.
        MPI.COMM_WORLD.Barrier()
        
        # Now try reading in the output
        #wout_file = os.path.join(os.path.dirname(__file__), 'wout_li383_low_res.nc')
        wout_file = 'wout_li383_low_res.nc'
        logger.info("About to read output file {}".format(wout_file))
        #ierr = 0
        #vmec.read_wout_mod.read_wout_file(wout_file, ierr)
        #self.assertEqual(ierr, 0)
        f = netcdf_file(wout_file, mmap=False)
        
        #self.assertAlmostEqual(vmec.read_wout_mod.betatot, \
        self.assertAlmostEqual(f.variables['betatotal'][()], \
                                   0.0426215030653306, places=4)

        #logger.info('iotaf.shape: {}'.format(vmec.read_wout_mod.iotaf.shape))
        #logger.info('rmnc.shape: {}'.format(vmec.read_wout_mod.rmnc.shape))

        #self.assertAlmostEqual(vmec.read_wout_mod.iotaf[-1], \
        iotaf = f.variables['iotaf'][()]
        self.assertAlmostEqual(iotaf[-1], \
                               0.6556508142482989, places=4)

        #self.assertAlmostEqual(vmec.read_wout_mod.rmnc[0, 0], \
        rmnc = f.variables['rmnc'][()]
        self.assertAlmostEqual(rmnc[0, 0], \
                               1.4760749266902973, places=4)

        f.close()
        logger.info("About to cleanup(True)")
        vmec.cleanup(True)

    def test_free_boundary_mgrid_resolution(self):
        """
        The free-boundary solution on a 50 mm mgrid (33 x 37 nodes) must
        agree with the limit of vanishing mgrid spacing, raxis = 1.600545 m
        and volume = 5.35831 m^3, extrapolated from bilinear interpolation
        on 3.1 mm and 1.6 mm grids. Bilinear interpolation of the 50 mm
        grid moves the axis by 48 mm, cubic interpolation by 0.2 mm.
        """
        ier, raxis, volume = run_free_boundary('mgrid_coarse', 33, 37)
        self.assertEqual(ier, 11)
        self.assertLess(abs(raxis - 1.600545), 1.0e-3)
        self.assertLess(abs(volume / 5.35831 - 1), 1.0e-3)

    def test_free_boundary_second_run(self):
        """
        A second free-boundary run in the same process gives the same result.
        """
        first = run_free_boundary('first', 33, 37)
        second = run_free_boundary('second', 33, 37)
        self.assertEqual(first[0], 11)
        self.assertEqual(second[0], 11)
        np.testing.assert_allclose(second[1:], first[1:], rtol=1.0e-12)


if __name__ == "__main__":
    unittest.main()
