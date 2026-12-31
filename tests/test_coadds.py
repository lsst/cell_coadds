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

import unittest
from collections.abc import Iterable, Mapping
from itertools import product

import numpy as np
from frozendict import frozendict

import lsst.cell_coadds.test_utils as test_utils
import lsst.geom as geom
import lsst.meas.base.tests
import lsst.utils.tests
from lsst.afw.geom import Polygon, Quadrupole
from lsst.afw.image import ExposureF, ImageF
from lsst.cell_coadds import (
    CellCoaddFitsReader,
    CellIdentifiers,
    CoaddInputs,
    CoaddUnits,
    CommonComponents,
    ExplodedCoadd,
    MultipleCellCoadd,
    ObservationIdentifiers,
    OwnedImagePlanes,
    PatchIdentifiers,
    SingleCellCoadd,
    StitchedCoadd,
    UniformGrid,
)
from lsst.meas.algorithms import SingleGaussianPsf
from lsst.skymap import Index2D


class BaseMultipleCellCoaddTestCase(lsst.utils.tests.TestCase):
    """A base class that provides a common set of methods."""

    psf_size: int
    psf_sigmas: Mapping[Index2D, float]
    border_size: int
    inner_size: int
    outer_size: int
    test_positions: Iterable[tuple[geom.Point2D, Index2D]]
    exposures: Mapping[Index2D, ExposureF]
    multiple_cell_coadd: MultipleCellCoadd

    @classmethod
    def setUpClass(cls) -> None:
        """Set up a multiple cell coadd with 2x2 cells."""
        np.random.seed(42)

        cls.nx, cls.ny = 3, 2
        cls.psf_sigmas = {
            Index2D(x=0, y=0): 1.2,
            Index2D(x=0, y=1): 0.7,
            Index2D(x=1, y=0): 0.9,
            Index2D(x=1, y=1): 1.1,
            Index2D(x=2, y=0): 1.3,
            Index2D(x=2, y=1): 0.8,
        }

        cls.border_size = 5
        # In practice, we expect this to be squares.
        # To check for any possible x, y swap, we use different values.
        cls.psf_size_x, cls.psf_size_y = 21, 23
        cls.inner_size_x, cls.inner_size_y = 17, 15
        cls.outer_size_x = cls.inner_size_x + 2 * cls.border_size
        cls.outer_size_y = cls.inner_size_y + 2 * cls.border_size
        # The origin should not be at (0, 0) for robust testing.
        cls.x0, cls.y0 = 5, 2
        cls.n_noise_realizations = 2

        patch_outer_bbox = geom.Box2I(
            geom.Point2I(cls.x0, cls.y0), geom.Extent2I(cls.nx * cls.inner_size_x, cls.ny * cls.inner_size_y)
        )
        patch_outer_bbox.grow(cls.border_size)

        # Add one star and one galaxy per quadrant.
        # The mapping of positions to cell indices assume inner_size = (17, 15)
        # and border_size = 5. If that is changed, these values need an update.
        sources = (
            # flux, centroid, shape
            (1000.0, geom.Point2D(cls.x0 + 6.3, cls.y0 + 7.2), None),
            (2500.0, geom.Point2D(cls.x0 + 16.8, cls.y0 + 18.3), None),
            (1500.0, geom.Point2D(cls.x0 + 21.2, cls.y0 + 5.1), None),
            (3200.0, geom.Point2D(cls.x0 + 16.1, cls.y0 + 23.9), None),
            (1800.0, geom.Point2D(cls.x0 + 44.7, cls.y0 + 8.9), None),
            (2100.0, geom.Point2D(cls.x0 + 34.1, cls.y0 + 19.2), None),
            (900.0, geom.Point2D(cls.x0 + 9.1, cls.y0 + 13.9), Quadrupole(2.5, 1.5, 0.8)),
            (1250.0, geom.Point2D(cls.x0 + 19.3, cls.y0 + 11.2), Quadrupole(1.5, 2.5, 0.75)),
            (2100.0, geom.Point2D(cls.x0 + 5.1, cls.y0 + 21.2), Quadrupole(1.7, 1.9, 0.05)),
            (2800.0, geom.Point2D(cls.x0 + 24.1, cls.y0 + 19.2), Quadrupole(1.9, 1.7, 0.1)),
            (2350.0, geom.Point2D(cls.x0 + 40.3, cls.y0 + 13.9), Quadrupole(1.8, 1.8, -0.4)),
            (4999.0, geom.Point2D(cls.x0 + 45.8, cls.y0 + 22.0), Quadrupole(1.6, 1.2, 0.2)),
        )

        # The test points are chosen to cover various corner cases assuming
        # inner_size = (17, 15) and border_size = 5. If that is changed, the
        # test points should be updated to not fall outside the coadd and still
        # cover the description in the inline comments. This is checked below.
        test_points = (
            geom.Point2D(cls.x0 + 5, cls.y0 + 4),  # inner point in lower left
            geom.Point2D(cls.x0 + 6, cls.y0 + 24),  # inner point in upper left
            geom.Point2D(cls.x0 + 25.2, cls.y0 + 7.8),  # inner point in lower middle
            geom.Point2D(cls.x0 + 23, cls.y0 + 22),  # inner point in upper middle
            geom.Point2D(cls.x0 + 39, cls.y0 + 9.4),  # inner point in lower right
            geom.Point2D(cls.x0 + 44, cls.y0 + 24),  # inner point in upper right
            # Some points that lie on the border
            geom.Point2D(cls.x0 + 33, cls.y0 + 24),  # inner point in upper right
            geom.Point2D(cls.x0 + 46, cls.y0 + 0),  # inner point in lower right
            geom.Point2D(cls.x0 + 19, cls.y0 + 16),  # inner point in upper middle
            geom.Point2D(cls.x0 + 17, cls.y0 + 8),  # inner point in lower middle
            geom.Point2D(cls.x0 + 0, cls.y0 + 29),  # inner point in upper left
            geom.Point2D(cls.x0 + 0, cls.y0 + 0),  # inner point in lower left
        )
        # A list of (point, cell_index) pairs.
        cls.test_positions = [
            (
                point,
                Index2D(
                    x=int((point.getX() - cls.x0) // cls.inner_size_x),
                    y=int((point.getY() - cls.y0) // cls.inner_size_y),
                ),
            )
            for point in test_points
        ]

        schema = lsst.meas.base.tests.TestDataset.makeMinimalSchema()

        single_cell_coadds = []
        cls.exposures = dict.fromkeys(cls.psf_sigmas.keys())

        data_id = test_utils.generate_data_id()
        common = CommonComponents(
            units=CoaddUnits.nJy,  # units here are arbitrary.
            wcs=test_utils.generate_wcs(),
            band=data_id["band"],
            identifiers=PatchIdentifiers.from_data_id(data_id),
            visit_polygons={  # This is arbitrary, just to check it if it goes through FITS persistence.
                ObservationIdentifiers(
                    instrument="dummy",
                    physical_filter="dummy-I",
                    visit=12345,
                    detector=67,
                    day_obs=20000101,
                ): Polygon(geom.Box2D(patch_outer_bbox))
            },
        )

        for x in range(cls.nx):
            for y in range(cls.ny):
                identifiers = CellIdentifiers(
                    cell=Index2D(x=x, y=y),
                    skymap=common.identifiers.skymap,
                    tract=common.identifiers.tract,
                    patch=common.identifiers.patch,
                    band=common.identifiers.band,
                )

                outer_bbox = geom.Box2I(
                    geom.Point2I(cls.x0 + x * cls.inner_size_x, cls.y0 + y * cls.inner_size_y),
                    geom.Extent2I(cls.inner_size_x, cls.inner_size_y),
                )
                outer_bbox.grow(cls.border_size)

                dataset = lsst.meas.base.tests.TestDataset(
                    patch_outer_bbox, psfSigma=cls.psf_sigmas[identifiers.cell]
                )

                for inst_flux, position, shape in sources:
                    dataset.addSource(inst_flux, position, shape)

                # Create a spatially varying variance plane.
                variance = ImageF(
                    # np.random.uniform returns an array with x-y flipped.
                    np.random.uniform(
                        0.8,
                        1.2,
                        (
                            cls.ny * cls.inner_size_y + 2 * cls.border_size,
                            cls.nx * cls.inner_size_x + 2 * cls.border_size,
                        ),
                    ).astype(np.float32),
                    xy0=outer_bbox.getMin(),
                )
                noise_realizations = [
                    ImageF(
                        np.random.normal(
                            0.0,
                            1.0,
                            (
                                cls.ny * cls.inner_size_y + 2 * cls.border_size,
                                cls.nx * cls.inner_size_x + 2 * cls.border_size,
                            ),
                        ).astype(np.float32)
                        * variance.array,
                        xy0=outer_bbox.getMin(),
                    )
                    for _ in range(cls.n_noise_realizations)
                ]
                mask_fraction = ImageF(
                    np.random.uniform(
                        0.0,
                        1.0,
                        (
                            cls.ny * cls.inner_size_y + 2 * cls.border_size,
                            cls.nx * cls.inner_size_x + 2 * cls.border_size,
                        ),
                    ).astype(np.float32),
                    xy0=outer_bbox.getMin(),
                )
                exposure, _ = dataset.realize(variance.getArray() ** 0.5, schema, randomSeed=123456789)
                cls.exposures[identifiers.cell] = exposure
                exposure = exposure[outer_bbox]
                image_plane = OwnedImagePlanes(
                    image=exposure.image,
                    variance=exposure.variance,
                    mask=exposure.mask,
                    noise_realizations=noise_realizations,
                    mask_fractions=mask_fraction,
                )
                aperture_correction_map = frozendict(
                    base_GaussianFlux_instFlux=0.9 * (x + 1),
                    base_GaussianFlux_instFluxErr=0.01 * (y + 1),
                    base_PsfFlux_instFlux=0.8 * (y + 2),
                    base_PsfFlux_instFluxErr=0.02 * (x + 2),
                )

                single_cell_coadds.append(
                    SingleCellCoadd(
                        outer=image_plane,
                        psf=SingleGaussianPsf(
                            cls.psf_size_x, cls.psf_size_y, cls.psf_sigmas[Index2D(x=x, y=y)]
                        ).computeKernelImage(outer_bbox.getCenter()),
                        inner_bbox=geom.Box2I(
                            geom.Point2I(cls.x0 + x * cls.inner_size_x, cls.y0 + y * cls.inner_size_y),
                            geom.Extent2I(cls.inner_size_x, cls.inner_size_y),
                        ),
                        inputs={
                            ObservationIdentifiers(
                                instrument="dummy",
                                physical_filter="dummy-I",
                                visit=12345,
                                detector=67,
                                day_obs=20000101,
                            ): CoaddInputs(
                                overlaps_center=True,
                                overlap_fraction=1.0,
                                unmasked_overlap_fraction=1.0,
                                weight=1.0,
                                psf_shape=Quadrupole(
                                    cls.psf_sigmas[Index2D(x=x, y=y)] ** 2,
                                    cls.psf_sigmas[Index2D(x=x, y=y)] ** 2,
                                ),
                                psf_shape_flag=False,
                            )
                        },
                        common=common,
                        identifiers=identifiers,
                        aperture_correction_map=aperture_correction_map,
                    )
                )

        grid_bbox = geom.Box2I(
            geom.Point2I(cls.x0, cls.y0), geom.Extent2I(cls.nx * cls.inner_size_x, cls.ny * cls.inner_size_y)
        )
        grid = UniformGrid.from_bbox_shape(grid_bbox, Index2D(x=cls.nx, y=cls.ny), padding=cls.border_size)

        for test_point, test_index in cls.test_positions:
            assert test_index == grid.index(
                geom.Point2I(test_point)
            ), f"Test point {test_point} is not in cell {test_index}."

        cls.multiple_cell_coadd = MultipleCellCoadd(
            single_cell_coadds,
            grid=grid,
            outer_cell_size=geom.Extent2I(cls.outer_size_x, cls.outer_size_y),
            inner_bbox=None,
            common=common,
            psf_image_size=geom.Extent2I(cls.psf_size_x, cls.psf_size_y),
        )

    @classmethod
    def tearDownClass(cls) -> None:  # noqa: D102
        # Docstring inherited
        del cls.multiple_cell_coadd
        del cls.exposures
        super().tearDownClass()

    def assertMultipleCellCoaddsEqual(self, mcc1: MultipleCellCoadd, mcc2: MultipleCellCoadd) -> None:
        """Check the equality of two instances of `MultipleCellCoadd`.

        Parameters
        ----------
        mcc1 : `MultipleCellCoadd`
            The MultipleCellCoadd created by reading a FITS file.
        mcc2 : `MultipleCellCoadd`
            The reference MultipleCellCoadd for comparison.
        """
        self.assertEqual(mcc1.band, mcc2.band)
        self.assertEqual(mcc1.identifiers, mcc2.identifiers)
        self.assertEqual(mcc1.inner_bbox, mcc2.inner_bbox)
        self.assertEqual(mcc1.outer_bbox, mcc2.outer_bbox)
        self.assertEqual(mcc1.outer_cell_size, mcc2.outer_cell_size)
        self.assertEqual(mcc1.grid, mcc2.grid)
        self.assertEqual(mcc1.mask_fraction_names, mcc2.mask_fraction_names)
        self.assertEqual(mcc1.n_noise_realizations, mcc2.n_noise_realizations)
        self.assertEqual(mcc1.psf_image_size, mcc2.psf_image_size)
        self.assertEqual(mcc1.units, mcc2.units)
        self.assertEqual(mcc1.wcs.getFitsMetadata().toString(), mcc2.wcs.getFitsMetadata().toString())

        # Check that the individual cells are identical.
        self.assertEqual(mcc1.cells.keys(), mcc2.cells.keys())
        for idx in mcc1.cells.keys():  # noqa: SIM118
            self.assertImagesEqual(mcc1.cells[idx].outer.image, mcc2.cells[idx].outer.image)
            self.assertMasksEqual(mcc1.cells[idx].outer.mask, mcc2.cells[idx].outer.mask)
            self.assertImagesEqual(mcc1.cells[idx].outer.variance, mcc2.cells[idx].outer.variance)
            self.assertImagesEqual(mcc1.cells[idx].outer.mask_fractions, mcc2.cells[idx].outer.mask_fractions)
            self.assertEqual(
                len(mcc1.cells[idx].outer.noise_realizations), len(mcc2.cells[idx].outer.noise_realizations)
            )
            for noise_id in range(len(mcc1.cells[idx].outer.noise_realizations)):
                with self.subTest(noise_id):
                    self.assertImagesEqual(
                        mcc1.cells[idx].outer.noise_realizations[noise_id],
                        mcc2.cells[idx].outer.noise_realizations[noise_id],
                    )
            self.assertImagesEqual(mcc1.cells[idx].psf_image, mcc2.cells[idx].psf_image)
            self.assertEqual(mcc1.cells[idx].inputs, mcc2.cells[idx].inputs)

            self.assertEqual(mcc1.cells[idx].band, mcc1.band)
            self.assertEqual(mcc1.cells[idx].common, mcc1.common)
            self.assertEqual(mcc1.cells[idx].units, mcc2.units)
            self.assertEqual(mcc1.cells[idx].wcs, mcc1.wcs)
            self.assertEqual(mcc1.cells[idx].aperture_correction_map, mcc2.cells[idx].aperture_correction_map)

            # Identifiers differ because of the ``cell`` component.
            # Check the other attributes within the identifiers.
            for attr in ("skymap", "tract", "patch", "band"):
                self.assertEqual(getattr(mcc1.cells[idx].identifiers, attr), getattr(mcc1.identifiers, attr))


class MultipleCellCoaddTestCase(BaseMultipleCellCoaddTestCase):
    """Test the construction and interfaces of MultipleCellCoadd."""

    def test_fits(self):
        """Test that we can write a coadd to a FITS file and read it."""
        with lsst.utils.tests.getTempFilePath(".fits") as filename:
            self.multiple_cell_coadd.write_fits(filename)
            mcc1 = MultipleCellCoadd.read_fits(filename)  # Test the readFits method.

            # Test the reader class.
            reader = CellCoaddFitsReader(filename)
            mcc2 = reader.readAsMultipleCellCoadd()

            wcs = reader.readWcs()

        self.assertMultipleCellCoaddsEqual(mcc1, self.multiple_cell_coadd)
        self.assertMultipleCellCoaddsEqual(mcc2, self.multiple_cell_coadd)
        # By transititve property of equality, mcc1 == mcc2.

        self.assertEqual(self.multiple_cell_coadd.band, self.multiple_cell_coadd.common.band)
        for poly in self.multiple_cell_coadd.common.visit_polygons.values():
            self.assertEqual(len(poly), 4)
        self.assertEqual(
            wcs.getFitsMetadata().toString(), self.multiple_cell_coadd.wcs.getFitsMetadata().toString()
        )

    def test_fits_incomplete_aperture_corrections(self):
        """Test that an aperture correction that only some cells have is NaN
        in the file for the others.
        """
        name = "base_PsfFlux_instFlux"
        incomplete = Index2D(x=1, y=0)
        cells = []
        for cell in self.multiple_cell_coadd.cells.values():
            ap_corr_map = dict(cell.aperture_correction_map)
            if cell.identifiers.cell == incomplete:
                del ap_corr_map[name]
            cells.append(
                SingleCellCoadd(
                    outer=cell.outer,
                    psf=cell.psf_image,
                    inner_bbox=cell.inner.bbox,
                    inputs=cell.inputs,
                    common=cell.common,
                    identifiers=cell.identifiers,
                    aperture_correction_map=frozendict(ap_corr_map),
                )
            )
        coadd = MultipleCellCoadd(
            cells,
            grid=self.multiple_cell_coadd.grid,
            outer_cell_size=self.multiple_cell_coadd.outer_cell_size,
            inner_bbox=None,
            common=self.multiple_cell_coadd.common,
            psf_image_size=self.multiple_cell_coadd.psf_image_size,
        )
        with lsst.utils.tests.getTempFilePath(".fits") as filename:
            coadd.write_fits(filename)
            result = MultipleCellCoadd.read_fits(filename)
        for index, cell in result.cells.items():
            with self.subTest(x=index.x, y=index.y):
                expected = dict(self.multiple_cell_coadd.cells[index].aperture_correction_map)
                ap_corr_map = dict(cell.aperture_correction_map)
                if index == incomplete:
                    del expected[name]
                    self.assertTrue(np.isnan(ap_corr_map.pop(name)))
                self.assertEqual(ap_corr_map, expected)

    def test_visit_count(self):
        """Test the visit_count method."""
        # Since we don't simulate coaddition from multiple warps, the cells are
        # all going to have just a single visit.
        for cellId, singleCellCoadd in self.multiple_cell_coadd.cells.items():
            with self.subTest(x=cellId.x, y=cellId.y):
                self.assertEqual(singleCellCoadd.visit_count, 1)

    def test_aperture_correction(self):
        """Test the aperture correction values are what we expect."""
        for cellId, single_cell_coadd in self.multiple_cell_coadd.cells.items():
            with self.subTest(x=cellId.x, y=cellId.y):
                ap_corr_map = single_cell_coadd.aperture_correction_map
                self.assertIsNotNone(ap_corr_map)
                self.assertEqual(ap_corr_map["base_GaussianFlux_instFlux"], 0.9 * (cellId.x + 1))
                self.assertEqual(ap_corr_map["base_GaussianFlux_instFluxErr"], 0.01 * (cellId.y + 1))
                self.assertEqual(ap_corr_map["base_PsfFlux_instFlux"], 0.8 * (cellId.y + 2))
                self.assertEqual(ap_corr_map["base_PsfFlux_instFluxErr"], 0.02 * (cellId.x + 2))


class ExplodedCoaddTestCase(BaseMultipleCellCoaddTestCase):
    """Test the construction and methods of an ExplodedCoadd instance."""

    exploded_coadd: ExplodedCoadd

    @classmethod
    def setUpClass(cls) -> None:  # noqa: D102
        # Docstring inherited
        super().setUpClass()
        cls.exploded_coadd = cls.multiple_cell_coadd.explode()

    @classmethod
    def tearDownClass(cls) -> None:  # noqa: D102
        # Docstring inherited
        del cls.exploded_coadd
        super().tearDownClass()

    def test_exploded_psf_image(self):
        """Show that psf_image sizes are absurd."""
        self.assertEqual(
            self.exploded_coadd.psf_image.getBBox().getDimensions(),
            geom.Extent2I(self.nx * self.psf_size_x, self.ny * self.psf_size_y),
        )
        for pad_psfs_with in (-999, -4, 0, 4, 8, 21, 40, 100):
            exploded_coadd = self.multiple_cell_coadd.explode(pad_psfs_with=pad_psfs_with)
            self.assertEqual(
                exploded_coadd.psf_image.getBBox().getDimensions(),
                geom.Extent2I(self.nx * self.outer_size_x, self.ny * self.outer_size_y),
            )

    def test_asMaskedImage(self):
        """Test the asMaskedImage method for an ExplodedCoadd object."""
        masked_image = self.exploded_coadd.asMaskedImage()
        masked_image.setXY0(self.multiple_cell_coadd.outer_bbox.getMin())
        base_bbox = self.multiple_cell_coadd.cells.first.outer.bbox
        for cell_x, cell_y in product(range(self.nx), range(self.ny)):
            bbox = base_bbox.shiftedBy(geom.Extent2I(cell_x * self.outer_size_x, cell_y * self.outer_size_y))
            with self.subTest(cell_x=cell_x, cell_y=cell_y):
                self.assertMaskedImagesEqual(
                    masked_image[bbox],
                    self.multiple_cell_coadd.cells[Index2D(cell_x, cell_y)].outer.asMaskedImage(),
                )


class StitchedCoaddTestCase(BaseMultipleCellCoaddTestCase):
    """Test the construction and methods of a StitchedCoadd instance."""

    stitched_coadd: StitchedCoadd

    @classmethod
    def setUpClass(cls) -> None:  # noqa: D102
        # Docstring inherited
        super().setUpClass()
        cls.stitched_coadd = cls.multiple_cell_coadd.stitch()

    @classmethod
    def tearDownClass(cls) -> None:  # noqa: D102
        # Docstring inherited
        del cls.stitched_coadd
        super().tearDownClass()

    def test_computeBBox(self):
        """Test the computeBBox method for a StitchedPsf object."""
        stitched_psf = self.stitched_coadd.psf

        psf_bbox = geom.Box2I(
            geom.Point2I(-(self.psf_size_x // 2), -(self.psf_size_y // 2)),
            geom.Extent2I(self.psf_size_x, self.psf_size_y),
        )

        for position, _ in self.test_positions:
            bbox = stitched_psf.computeBBox(position)
            self.assertEqual(bbox, psf_bbox)

    def test_computeShape(self):
        """Test the computeShape method for a StitchedPsf object."""
        stitched_psf = self.stitched_coadd.psf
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

    def test_computeKernelImage(self):
        """Test the computeKernelImage method for a StitchedPsf object."""
        stitched_psf = self.stitched_coadd.psf
        psf_bbox = geom.Box2I(
            geom.Point2I(-(self.psf_size_x // 2), -(self.psf_size_y // 2)),
            geom.Extent2I(self.psf_size_x, self.psf_size_y),
        )

        for position, cell_index in self.test_positions:
            image1 = stitched_psf.computeKernelImage(position)
            image2 = SingleGaussianPsf(
                self.psf_size_x, self.psf_size_y, self.psf_sigmas[cell_index]
            ).computeKernelImage(position)
            self.assertImagesEqual(image1, image2)
            self.assertEqual(image1.getBBox(), psf_bbox)

    def test_computeImage(self):
        """Test the computeImage method for a StitchedPsf object."""
        stitched_psf = self.stitched_coadd.psf
        psf_extent = geom.Extent2I(self.psf_size_x, self.psf_size_y)

        for position, cell_index in self.test_positions:
            image1 = stitched_psf.computeImage(position)
            image2 = SingleGaussianPsf(
                self.psf_size_x, self.psf_size_y, self.psf_sigmas[cell_index]
            ).computeImage(position)
            self.assertImagesEqual(image1, image2)
            self.assertEqual(image1.getBBox().getDimensions(), psf_extent)

    def test_computeImage_computeKernelImage(self):
        """Test that computeImage called at integer points gives the same
        result as calling computeKernelImage.
        """
        stitched_psf = self.stitched_coadd.psf
        for position, _cell_index in self.test_positions:
            pos = geom.Point2D(geom.Point2I(position))  # round to integer
            image1 = stitched_psf.computeKernelImage(pos)
            image2 = stitched_psf.computeImage(pos)
            self.assertImagesEqual(image1, image2)

    def test_computeApetureFlux(self):
        """Test the computeApertureFlux method for a StitchedPsf object."""
        stitched_psf = self.stitched_coadd.psf
        for position, cell_index in self.test_positions:
            flux1sigma = stitched_psf.computeApertureFlux(self.psf_sigmas[cell_index], position=position)
            self.assertAlmostEqual(flux1sigma, 0.39, delta=5e-2)

            flux3sigma = stitched_psf.computeApertureFlux(
                3.0 * self.psf_sigmas[cell_index], position=position
            )
            self.assertAlmostEqual(flux3sigma, 0.97, delta=2e-2)

    def test_asExposure(self):
        """Test the asExposure method for a StitchedCoadd object."""
        exposure = self.stitched_coadd.asExposure()

        # Check that the bounding box is correct.
        bbox = exposure.getBBox()
        self.assertEqual(bbox.getWidth(), self.inner_size_x * self.nx + 2 * self.border_size)
        self.assertEqual(bbox.getHeight(), self.inner_size_y * self.ny + 2 * self.border_size)

        for y in range(self.ny):
            for x in range(self.nx):
                bbox = geom.Box2I(
                    geom.Point2I(self.x0 + x * self.inner_size_x, self.y0 + y * self.inner_size_y),
                    geom.Extent2I(self.inner_size_x, self.inner_size_y),
                )
                index = Index2D(x=x, y=y)
                self.assertMaskedImagesEqual(exposure[bbox], self.exposures[index][bbox])

        self.assertMaskedImagesEqual(self.stitched_coadd.asExposure(noise_index=None), exposure)
        for noise_index in range(self.n_noise_realizations):
            noise_exposure = self.stitched_coadd.asExposure(noise_index=noise_index)

            self.assertImagesEqual(noise_exposure.variance, exposure.variance)
            self.assertImagesEqual(noise_exposure.mask, exposure.mask)

            for y in range(self.ny):
                for x in range(self.nx):
                    bbox = geom.Box2I(
                        geom.Point2I(self.x0 + x * self.inner_size_x, self.y0 + y * self.inner_size_y),
                        geom.Extent2I(self.inner_size_x, self.inner_size_y),
                    )
                    index = Index2D(x=x, y=y)
                    self.assertImagesEqual(
                        noise_exposure.image[bbox],
                        self.multiple_cell_coadd.cells[index].outer.noise_realizations[noise_index][bbox],
                    )

        with self.assertRaises(ValueError):
            self.stitched_coadd.asExposure(noise_index=self.n_noise_realizations)

    def test_aperture_correction(self):
        """Test the aperture correction values are what we expect."""
        ap_corr_map = self.stitched_coadd.ap_corr_map
        algorithm_names = ap_corr_map.keys()

        for (position, cellId), algorithm_name in product(self.test_positions, algorithm_names):
            with self.subTest(x=cellId.x, y=cellId.y, algorithm_name=algorithm_name):
                field_name = algorithm_name
                self.assertEqual(
                    ap_corr_map[field_name].evaluate(position),
                    self.multiple_cell_coadd.cells[cellId].aperture_correction_map[field_name],
                )

    def test_inputs(self):
        """Test that the inputs are populated correctly on stitching."""
        inputs = self.stitched_coadd.ccds
        for position, cellId in self.test_positions:
            with self.subTest(x=cellId.x, y=cellId.y):
                self.assertEqual(
                    inputs.subsetContaining(position),
                    tuple(self.multiple_cell_coadd.cells[cellId].inputs.keys()),
                )
        self.assertEqual(len(self.stitched_coadd.visits), 1)

    def test_coaddInputs(self):
        """Test that the inputs are populated when converted to Exposure."""
        inputs = self.stitched_coadd.asExposure().getInfo().getCoaddInputs()
        for position, _ in self.test_positions:
            ccds = inputs.subset_containing_ccds(position, None)
            visits = inputs.subset_containing_visits(position, None)
            with self.subTest(x=position.x, y=position.y):
                self.assertEqual(len(ccds), 1)
                self.assertEqual(len(visits), 1)

    def test_borders(self):
        """Test that the borders are populated correctly on stitching."""
        mi = self.stitched_coadd.asMaskedImage()

        # Check that the borders are not all zero.
        with self.assertRaises(AssertionError):
            np.testing.assert_array_equal(mi.image.array[: self.border_size, :], 0)
        with self.assertRaises(AssertionError):
            np.testing.assert_array_equal(mi.image.array[-self.border_size :, :], 0)
        with self.assertRaises(AssertionError):
            np.testing.assert_array_equal(mi.image.array[:, : self.border_size], 0)
        with self.assertRaises(AssertionError):
            np.testing.assert_array_equal(mi.image.array[:, -self.border_size :], 0)

    def test_fits(self):
        """Test that we can write an Exposure with StitchedPsf to a FITS file
        and read it.
        """
        write_exposure = self.stitched_coadd.asExposure()
        with lsst.utils.tests.getTempFilePath(".fits") as filename:
            write_exposure.writeFits(filename)
            read_exposure = ExposureF.readFits(filename)  # Test the readFits method.

        # Test that the image planes are identical.
        self.assertMaskedImagesEqual(read_exposure, write_exposure)

        # Test the PSF images in the StitchedPsf.
        for index in write_exposure.psf.images.indices():
            self.assertImagesEqual(read_exposure.psf.images[index], write_exposure.psf.images[index])

        # Test that the WCSs are equal.
        self.assertEqual(
            read_exposure.wcs.getFitsMetadata().toString(),
            write_exposure.wcs.getFitsMetadata().toString(),
        )


class TestMemory(lsst.utils.tests.MemoryTestCase):
    """Check for resource/memory leaks."""


def setup_module(module):  # noqa: D103
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
