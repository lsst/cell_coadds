# This file is part of cell_coadds.
#
# Developed for the LSST Data Management System.
# This product includes software developed by the LSST Project
# (https://www.lsst.org).
# See the COPYRIGHT file at the top-level directory of this distribution
# for details of code ownership.
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.

import pickle
import re
import unittest

import numpy as np

import lsst.geom as geom
import lsst.meas.base.tests
import lsst.utils.tests
from lsst.afw.detection import GaussianPsf, InvalidPsfError
from lsst.afw.image import ImageD
from lsst.cell_coadds import GridContainer, StitchedPsf, UniformGrid
from lsst.meas.algorithms import SingleGaussianPsf
from lsst.skymap import Index2D


class StitchedPsfTestCase(lsst.utils.tests.TestCase):
    """Test the methods of StitchedPsf class."""

    @classmethod
    def setUpClass(cls) -> None:  # noqa: D102
        super().setUpClass()

        shape = Index2D(x=3, y=2)

        cls.psf_size = 15
        cls.psf_sigmas = {
            Index2D(x=0, y=0): 1.2,
            Index2D(x=0, y=1): 0.7,
            Index2D(x=1, y=0): 0.9,
            Index2D(x=1, y=1): 1.1,
            Index2D(x=2, y=0): 1.3,
            Index2D(x=2, y=1): 0.8,
        }

        gc = GridContainer[ImageD](shape)
        for key, sigma in cls.psf_sigmas.items():
            # It does not matter where we compute the kernel image.
            # Pick any point.
            gc[key] = GaussianPsf(cls.psf_size, cls.psf_size, sigma).computeKernelImage(geom.Point2D(1, 1))

        grid = UniformGrid(cell_size=geom.Extent2I(cls.psf_size, cls.psf_size), shape=shape)

        cls.psf = StitchedPsf(gc, grid)

        cls.test_positions = (
            (geom.Point2D(5, 4), Index2D(x=0, y=0)),  # inner point in lower left
            (geom.Point2D(6, 24), Index2D(x=0, y=1)),  # inner point in upper left
            (geom.Point2D(23.2, 7.8), Index2D(x=1, y=0)),  # inner point in lower middle
            (geom.Point2D(21, 22), Index2D(x=1, y=1)),  # inner point in upper middle
            (geom.Point2D(37, 9.4), Index2D(x=2, y=0)),  # inner point in lower right
            (geom.Point2D(42, 24), Index2D(x=2, y=1)),  # inner point in upper right
            # Some points that lie on the border
            (geom.Point2D(31, 24), Index2D(x=2, y=1)),  # inner point in upper right
            (geom.Point2D(44, 0), Index2D(x=2, y=0)),  # inner point in lower right
            (geom.Point2D(17, 16), Index2D(x=1, y=1)),  # inner point in upper middle
            (geom.Point2D(15, 8), Index2D(x=1, y=0)),  # inner point in lower middle
            (geom.Point2D(0, 29), Index2D(x=0, y=1)),  # inner point in upper left
            (geom.Point2D(0, 0), Index2D(x=0, y=0)),  # inner point in lower left
        )

    def test_resized(self):
        """Test that the resized method works as it should."""
        original_bbox = self.psf.computeBBox(self.psf.getAveragePosition())
        # Resizing to original size should leave everything unchanged.
        psf = self.psf.resized(self.psf_size, self.psf_size)
        self.assertEqual(psf.getAveragePosition(), self.psf.getAveragePosition())
        self.assertEqual(
            psf.computeBBox(psf.getAveragePosition()), self.psf.computeBBox(self.psf.getAveragePosition())
        )
        self.assertImagesEqual(
            psf.computeKernelImage(psf.getAveragePosition()),
            self.psf.computeKernelImage(self.psf.getAveragePosition()),
        )
        self.assertEqual(psf, self.psf)

        # Resize to a rectangular postage stamp
        psf = self.psf.resized(25, 21)
        self.assertEqual(self.psf.computeBBox(self.psf.getAveragePosition()), original_bbox)
        self.assertEqual(psf.computeBBox(psf.getAveragePosition()).getDimensions(), geom.Extent2I(25, 21))
        self.assertEqual(
            psf.computeBBox(psf.getAveragePosition()).getCenter(),
            self.psf.computeBBox(self.psf.getAveragePosition()).getCenter(),
        )
        self.assertNotEqual(psf, self.psf)

        # Test that resizing to even dimensions throws an error
        for width, height, guard, got in (
            (26, 22, "resized width", 26),  # even, even
            (25, 22, "resized height", 22),  # odd, even
            (26, 21, "resized width", 26),  # even, odd
        ):
            with (
                self.subTest(width=width, height=height),
                self.assertRaisesRegex(
                    ValueError, re.escape(f"{guard} must be a positive odd integer; got {got}.")
                ),
            ):
                self.psf.resized(width, height)

    def test_resized_rejects_non_positive_dimensions(self):
        """Test that we raise when resizing to invalid dimensions."""
        for width, height, guard, got in (
            (-3, self.psf_size, "resized width", -3),
            (0, self.psf_size, "resized width", 0),
            (self.psf_size, -3, "resized height", -3),
            (self.psf_size, 0, "resized height", 0),
        ):
            with (
                self.subTest(width=width, height=height),
                self.assertRaisesRegex(
                    ValueError, re.escape(f"{guard} must be a positive odd integer; got {got}.")
                ),
            ):
                self.psf.resized(width, height)

    def grid_with(self, replacements):
        """Return the fixture's grid with the given cells replaced."""
        gc = GridContainer[ImageD](self.psf.grid.shape)
        for cell in self.psf.images.indices():
            gc[cell] = replacements.get(cell, self.psf.images[cell])
        return gc

    def sparse_grid(self, missing):
        """Make a version of the test grid container with missing cells.

        Parameters
        ----------
        missing : `~lsst.skymap.Index2D` or `None`
            Cell to leave unset, or `None` for all four cells.

        Returns
        -------
        images : `GridContainer`
            The stamps of the 2x2 grid other than ``missing``.
        grid : `UniformGrid`
            The 2x2 grid those cells belong to.
        """
        shape = Index2D(x=2, y=2)
        images = GridContainer[ImageD](shape)
        for cell in self.psf.images:
            if cell != missing and cell.x < shape.x and cell.y < shape.y:
                images[cell] = self.psf.images[cell]
        grid = UniformGrid(cell_size=geom.Extent2I(self.psf_size, self.psf_size), shape=shape)
        return images, grid

    def test_validate_stamps_reject_differing_shapes(self):
        """Test an invalid grid where one cell has a different shape."""
        intruder = ImageD(geom.Box2I(geom.Point2I(-8, -8), geom.Extent2I(17, 17)), initialValue=1.0 / 289)
        with self.assertRaisesRegex(ValueError, "same shape"):
            StitchedPsf(self.grid_with({Index2D(x=0, y=0): intruder}), self.psf.grid)

    def test_validate_stamps_reject_even_dimensions(self):
        """Test that even-dimension PSF images are rejected."""
        size = self.psf_size
        even = ImageD(
            geom.Box2I(geom.Point2I(-(size // 2), -((size + 1) // 2)), geom.Extent2I(size, size + 1)),
            initialValue=1.0 / (size * (size + 1)),
        )
        with self.assertRaisesRegex(ValueError, "odd"):
            StitchedPsf(self.grid_with(dict.fromkeys(self.psf.images.indices(), even)), self.psf.grid)

    def test_validate_stamps_reject_off_center_origin(self):
        """Test that PSFs images with bad origins are rejected."""
        size = self.psf_size
        shifted = ImageD(
            geom.Box2I(geom.Point2I(-(size // 2) + 1, -(size // 2)), geom.Extent2I(size, size)),
            initialValue=1.0 / (size * size),
        )
        with self.assertRaisesRegex(ValueError, "xy0"):
            StitchedPsf(self.grid_with({Index2D(x=2, y=1): shifted}), self.psf.grid)

    def test_clone(self):
        """Test that the clone method works."""
        psf = self.psf
        cloned = psf.clone()
        # Check that the cloned version is an exact replica of the original.
        # self.assertEqual(psf, cloned)  # Should there be an __eq__ method?
        self.assertEqual(psf.getAveragePosition(), cloned.getAveragePosition())
        self.assertEqual(
            psf.computeBBox(psf.getAveragePosition()), cloned.computeBBox(cloned.getAveragePosition())
        )
        self.assertImagesEqual(
            psf.computeKernelImage(psf.getAveragePosition()),
            cloned.computeKernelImage(cloned.getAveragePosition()),
        )
        self.assertEqual(psf, cloned)
        psf = psf.resized(41, 41)
        # Now that one of them has been resized, they should not be equal.
        self.assertNotEqual(
            psf.computeBBox(psf.getAveragePosition()), cloned.computeBBox(cloned.getAveragePosition())
        )
        with self.assertRaises(TypeError):
            self.assertImagesEqual(
                psf.computeKernelImage(psf.getAveragePosition()),
                cloned.computeKernelImage(cloned.getAveragePosition()),
            )
        self.assertNotEqual(psf, cloned)

    def test_computeKernelImage(self):
        """Test the computeKernelImage method for a StitchedPsf object."""
        stitched_psf = self.psf
        psf_bbox = geom.Box2I(
            geom.Point2I(-(self.psf_size // 2), -(self.psf_size // 2)),
            geom.Extent2I(self.psf_size, self.psf_size),
        )

        for position, cell_index in self.test_positions:
            image1 = stitched_psf.computeKernelImage(position)
            image2 = SingleGaussianPsf(
                self.psf_size, self.psf_size, self.psf_sigmas[cell_index]
            ).computeKernelImage(position)
            # Small differences may exist due to differences in evaluating
            # GaussianPsf vs. SingleGaussianPsf
            self.assertImagesAlmostEqual(image1, image2, atol=2e-16)
            self.assertEqual(image1.getBBox(), psf_bbox)

    def test_computeBBox(self):
        """Test the computeBBox method for a StitchedPsf object."""
        psf = self.psf
        psf_bbox = geom.Box2I(
            geom.Point2I(-(self.psf_size // 2), -(self.psf_size // 2)),
            geom.Extent2I(self.psf_size, self.psf_size),
        )

        for position, _ in self.test_positions:
            bbox = psf.computeBBox(position)
            self.assertEqual(bbox, psf_bbox)

    def test_computeShape(self):
        """Test the results from the computeShape method on a StitchedPsf
        object matches the true input.
        """
        stitched_psf = self.psf
        for position, cell_index in self.test_positions:
            psf_shape = stitched_psf.computeShape(position)  # check we can compute shape
            self.assertIsNot(psf_shape.getIxx(), np.nan)
            self.assertIsNot(psf_shape.getIyy(), np.nan)
            self.assertIsNot(psf_shape.getIxy(), np.nan)

            # Moments measured from pixellated images are significantly
            # underestimated for small PSFs.
            if self.psf_sigmas[cell_index] >= 1.0:
                self.assertAlmostEqual(psf_shape.getIxx(), self.psf_sigmas[cell_index] ** 2, delta=1e-3)
                self.assertAlmostEqual(psf_shape.getIyy(), self.psf_sigmas[cell_index] ** 2, delta=1e-3)
                self.assertAlmostEqual(psf_shape.getIxy(), 0.0)

    def test_computeApertureFlux(self):
        """Test that the results from the computeApertureFlux method on a
        StitchedPsf object returns the analytical results for a Gaussian PSF.
        """
        stitched_psf = self.psf
        for position, cell_index in self.test_positions:
            flux1sigma = stitched_psf.computeApertureFlux(self.psf_sigmas[cell_index], position=position)
            self.assertAlmostEqual(flux1sigma, 0.39, delta=5e-2)

            flux3sigma = stitched_psf.computeApertureFlux(
                3.0 * self.psf_sigmas[cell_index], position=position
            )
            self.assertAlmostEqual(flux3sigma, 0.97, delta=2e-2)

    def test_computeImage(self):
        """Test the computeImage method for a StitchedPsf object produces
        the same result as that on GaussianPsf for Gaussian PSFs.
        """
        stitched_psf = self.psf
        psf_extent = geom.Extent2I(self.psf_size, self.psf_size)

        for position, cell_index in self.test_positions:
            image1 = stitched_psf.computeImage(position)
            image2 = GaussianPsf(self.psf_size, self.psf_size, self.psf_sigmas[cell_index]).computeImage(
                position
            )
            self.assertImagesEqual(image1, image2)
            self.assertEqual(image1.getBBox().getDimensions(), psf_extent)

    def test_computeImage_computeKernelImage(self):
        """Test that computeImage called at integer points gives the same
        result as calling computeKernelImage.
        """
        stitched_psf = self.psf
        for position, _cell_index in self.test_positions:
            pos = geom.Point2D(geom.Point2I(position))  # round to integer
            image1 = stitched_psf.computeKernelImage(pos)
            image2 = stitched_psf.computeImage(pos)
            self.assertImagesEqual(image1, image2)

    def test_pickle(self):
        """Test that StitchedPsf objects can be pickled and unpickled."""
        self.assertTrue(self.psf.isPersistable())
        stream = pickle.dumps(self.psf)
        psf = pickle.loads(stream)
        self.assertEqual(psf.getAveragePosition(), self.psf.getAveragePosition())
        self.assertEqual(
            psf.computeBBox(psf.getAveragePosition()), self.psf.computeBBox(self.psf.getAveragePosition())
        )
        self.assertImagesEqual(
            psf.computeKernelImage(psf.getAveragePosition()),
            self.psf.computeKernelImage(self.psf.getAveragePosition()),
        )
        self.assertEqual(psf, self.psf)

    def test_invalid_psf_error_no_inputs(self):
        """Test that InvalidPsfError is raised when no inputs exist."""
        stitched_psf = self.psf

        # Test positions that are outside the grid coverage
        # The grid covers indices (0,0), (0,1), (1,0), (1,1), (2,0), (2,1)
        # Test position that maps to a non-existent grid cell
        invalid_position = geom.Point2D(-10, -10)  # Far outside the grid
        err_msg = "No inputs exists at position."
        # Test that computeBBox raises InvalidPsfError
        with self.assertRaises(InvalidPsfError, msg=err_msg):
            stitched_psf.computeBBox(invalid_position)

        # Test that computeKernelImage raises InvalidPsfError
        with self.assertRaises(InvalidPsfError, msg=err_msg):
            stitched_psf.computeKernelImage(invalid_position)


class TestMemory(lsst.utils.tests.MemoryTestCase):
    """Test for memory/resource leaks."""


def setup_module(module):  # noqa: D103
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
