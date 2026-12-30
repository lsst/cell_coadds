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

"""Module to handle FITS serialization and de-serialization.

The routines to write and read the files are in the same module, as a change to
one is typically accompanied by a corresponding change to another. Code changes
relating to writing the file must bump to the version number denoted by the
module constant FILE_FORMAT_VERSION.

Although the typical use case is for newer versions of the code to read files
written by an older version, for the purposes of deciding the newer version
string, it is helpful to think about an older version of the reader attempting
to read a newer version of the file on disk. The policy for bumping the version
is as follows:

1. When the on-disk file format written by this module changes such that the
previous version of the reader can still read files written by the newer
version, then there should be a minor bump.

2. When the on-disk format written by this module changes in a way that will
prevent the previous version of the reader from reading a file produced by the
current version of the module, then there should be a major bump. This usually
means that the new version of the reader cannot read older file either,
save the temporary support with deprecation warnings, possibly until a new
release of the Science Pipelines is made.

Examples
--------
1. A file with VERSION=1.3 should still be readable by the reader in
this module when the module-level constant FILE_FORMAT_VERSION=1.4. A file
written with VERSION=1.4 will typically be readable by a reader when the
module-level FILE_FORMAT_VERSION=1.3, although such a use case is not expected.
A concrete example of change
that requires only a minor bump is adding another BinTable that keeps track of
the input visits.

2. An example of major change would be migrating from using
BinTableHDU to ImageHDU to save data. Even if the reader supports reading
either of this formats based on the value of VERSION from the header, it should
be a major change because the previous version of the reader cannot read data
from ImageHDUs.

Unit tests only check that a file written can be read by the concurrent version
of the module, but not by any of the previous ones. Hence, bumping
FILE_FORMAT_VERSION to the appropriate value is ultimately at the discretion of
the developers.

A major bump must also be recorded in the `isCompatibleWith` method.
It is plausible that different (non-consequent) major format versions can be
read by the same reader (due to reverting back to an earlier format, or to
something very similar). `isCompatibleWith` method offers the convenience of
checking if a particular format version can be read by the current reader.

Note that major version 0 is considered unstable and experimental and none of
the guarantee above applies.
"""

from __future__ import annotations

__all__ = (
    "CellCoaddFitsFormatter",
    "CellCoaddFitsReader",
    "IncompatibleVersionError",
    "writeMultipleCellCoaddAsFits",
)

import logging
import os
from collections.abc import Mapping
from dataclasses import dataclass
from typing import Any

import numpy as np
from astropy.io import fits
from astropy.table import Table
from frozendict import frozendict
from numpy.typing import DTypeLike
from packaging import version

import lsst.afw.geom as afwGeom
import lsst.afw.image as afwImage
from lsst.afw.image import ImageD, ImageF
from lsst.daf.base import PropertySet
from lsst.geom import Box2I, Extent2I, Point2D, Point2I
from lsst.obs.base.formatters.fitsGeneric import FitsGenericFormatter
from lsst.skymap import Index2D

from ._coadd_ap_corr_map import EMPTY_AP_CORR_MAP
from ._common_components import CoaddUnits, CommonComponents
from ._grid_container import GridContainer
from ._identifiers import CellIdentifiers, ObservationIdentifiers, PatchIdentifiers
from ._image_planes import OwnedImagePlanes
from ._multiple_cell_coadd import MultipleCellCoadd
from ._single_cell_coadd import CoaddInputs, SingleCellCoadd
from ._uniform_grid import UniformGrid
from .typing_helpers import SingleCellCoaddApCorrMap

FILE_FORMAT_VERSION = "0.9"
"""Version number for the file format as persisted, presented as a string of
the form M.m, where M is the major version, m is the minor version.
"""

MAX_POLYGON_VERTICES = 8
"""Maximum number of vertices the overlap polygon region between a per-detector
warp and the patch bounding box can have."""
# --------------
# |  /      \  |
# | /        \ |
# |/          \|
# |            |
# |            |
# |\           |
# | \         /|
# |  \       / |
# --------------

logger = logging.getLogger(__name__)


class IncompatibleVersionError(RuntimeError):
    """Exception raised when the CellCoaddFitsReader version is not compatible
    with the FITS file attempted to read.
    """


@dataclass
class VisitRecord:
    """A dataclass to hold relevant info about a visit.

    This is intended for use with this module.
    """

    visit: int
    day_obs: int
    physical_filter: str


class CellCoaddFitsFormatter(FitsGenericFormatter):
    """Interface for writing and reading cell coadds to/from FITS files.

    This assumes the existence of readFits and writeFits methods (for now).
    """


class CellCoaddFitsReader:
    """A reader class to read from a FITS file and produce cell-based coadds.

    This reader class has read methods that can either return a single
    component without reading the entire file (e.g., readBBox, readWcs)
    and read methods that return a full coadd (e.g.,
    readAsMultipleCellCoadd, readAsExplodedCellCoadd, readAsStitchedCoadd).

    Parameters
    ----------
    filename : `str`
        The name of the FITS file to read.
    """

    # Minimum and maximum compatible file format versions are listed as
    # iterables so as to allow for discontiguous intervals.
    MINIMUM_FILE_FORMAT_VERSIONS = ("0.1",)
    MAXIMUM_FILE_FORMAT_VERSIONS = ("1.0",)

    def __init__(self, filename: str) -> None:
        if not os.path.exists(filename):
            raise FileNotFoundError(f"File {filename} not found")

        self.filename = filename

    @classmethod
    def isCompatibleWith(cls, written_version: str, /) -> bool:
        """Check if the serialization version is compatible with the reader.

        This is a convenience method to ask if the current version of this
        class can read a file, based on the VERSION in its header.

        Parameters
        ----------
        written_version: `str`
            The VERSION of the file to be read.

        Returns
        -------
        compatible : `bool`
            Whether the reader can read a file whose VERSION is
            ``written_version``.

        Notes
        -----
        This accepts the other version as a positional argument only.
        """
        written_version_object = version.parse(written_version)
        for min_version, max_version in zip(
            cls.MINIMUM_FILE_FORMAT_VERSIONS,
            cls.MAXIMUM_FILE_FORMAT_VERSIONS,
            strict=True,
        ):
            if version.parse(min_version) <= written_version_object < version.parse(max_version):
                return True

        return False

    def readAsMultipleCellCoadd(self) -> MultipleCellCoadd:
        """Read the FITS file as a MultipleCellCoadd object.

        Raises
        ------
        IncompatibleError
            Raised if the version of this module that wrote the file is
            incompatible with this module that is reading it in.
        ValueError
            Raised if the outer cell size is not padded equally in either
            direction or by an even number of pixels.
        """
        with fits.open(self.filename) as hdu_list:
            header = hdu_list[1].header
            written_version = header.get("VERSION", "0.1")
            if not self.isCompatibleWith(written_version):
                raise IncompatibleVersionError(
                    f"{self.filename} was written with version {written_version}"
                    f"but attempting to read it with a reader designed for {FILE_FORMAT_VERSION}"
                )
            if written_version != FILE_FORMAT_VERSION:
                logger.info(
                    "Reading %s having version %s with reader designed for %s",
                    self.filename,
                    written_version,
                    FILE_FORMAT_VERSION,
                )

            written_version = version.parse(written_version)

            # TODO: Remove this when FILE_FORMAT_VERSION is bumped to 1.0
            if written_version < version.parse("0.3"):
                header.rename_keyword("BAND", "FILTER")

            data = hdu_list[1].data

            # Read in WCS
            ps = PropertySet()
            ps.update(hdu_list[0].header)
            wcs = afwGeom.makeSkyWcs(ps)

            # Build the quantities needed to construct a MultipleCellCoadd.
            if written_version >= version.parse("0.4"):
                coadd_units = header["TUNIT2"]
            else:
                logger.info("Attemping to set pixel units from TUNIT1.")
                coadd_units = header.get("TUNIT1", CoaddUnits.legacy.name)

            outer_cell_size = Extent2I(header["OCELL1"], header["OCELL2"])
            psf_image_size = Extent2I(header["PSFSIZE1"], header["PSFSIZE2"])

            grid_cell_size = Extent2I(header["GRCELL1"], header["GRCELL2"])  # Inner size of a single cell.
            grid_shape = Extent2I(header["GRSHAPE1"], header["GRSHAPE2"])
            grid_min = Point2I(header["GRMIN1"], header["GRMIN2"])
            grid_padding_extent = outer_cell_size - grid_cell_size
            # In hindsight, it would have been easier to store the padding as a
            # separate keyword in the header instead of OCELL1 and OCELL2.
            # This can be done when the file format is bumped to 1.0.
            if grid_padding_extent.x != grid_padding_extent.y:
                raise ValueError(
                    "Outer cell size is not padded equally in either directions. "
                    f"Got {outer_cell_size} and {grid_cell_size}."
                )
            if grid_padding_extent.x % 2 != 0:
                raise ValueError(
                    "Outer cell size is not padded by an even number of pixels. "
                    f"Got {outer_cell_size} and {grid_cell_size}."
                )
            grid_padding = grid_padding_extent.x // 2
            grid = UniformGrid(cell_size=grid_cell_size, shape=grid_shape, padding=grid_padding, min=grid_min)

            # This is the inner bounding box for the multiple cell coadd
            inner_bbox = Box2I(
                Point2I(header["INBBOX11"], header["INBBOX12"]),
                Point2I(header["INBBOX21"], header["INBBOX22"]),
            )

            # Attempt to get inputs for each cell.
            inputs = GridContainer[dict[ObservationIdentifiers, CoaddInputs]](shape=grid.shape)
            coadd_input = CoaddInputs(  # default version for written_version <= 0.5.
                overlaps_center=True,
                overlap_fraction=1.0,
                unmasked_overlap_fraction=1.0,
                weight=0.0,
                psf_shape=afwGeom.Quadrupole(),
                psf_shape_flag=True,
            )
            visit_polygons = {}
            if written_version >= version.parse("0.3"):
                if written_version >= version.parse("0.6"):
                    visit_hdu = hdu_list[hdu_list.index_of("VISIT_SUMMARY")].data
                else:
                    visit_hdu = hdu_list[hdu_list.index_of("VISIT")].data

                visit_dict = {
                    row["visit"]: VisitRecord(
                        visit=row["visit"],
                        physical_filter=(
                            row["physical_filter"]
                            if written_version >= version.parse("0.8")
                            else header["FILTER"]
                        ),
                        day_obs=row["day_obs"] if written_version >= version.parse("0.8") else 00000000,
                    )
                    for row in visit_hdu
                }
                link_table = hdu_list[hdu_list.index_of("CELL")].data

                if written_version >= version.parse("0.6"):
                    mask_definitions = hdu_list[hdu_list.index_of("MASKDEF")].data
                    mask_plane_dict = {}
                    for mask_name, mask_value in mask_definitions:
                        afwImage.Mask.addMaskPlane(mask_name)
                        mask_plane_dict[mask_name] = mask_value
                else:
                    logger.warning(
                        "Mask definitions can be incorrect since this was written with "
                        "FILE_FORMAT_VERSION %s < 0.6",
                        header["VERSION"],
                    )
                    mask_plane_dict = None

                if written_version >= version.parse("0.6"):
                    visit_summary_hdu = hdu_list[hdu_list.index_of("VISIT_SUMMARY")]
                    for row in visit_summary_hdu.data:
                        visit = int(row["visit"])
                        obs_id = ObservationIdentifiers(
                            instrument=header["INSTRUME"],
                            visit=visit,
                            detector=row["detector"],
                            day_obs=visit_dict[visit].day_obs,
                            physical_filter=visit_dict[visit].physical_filter,
                        )
                        if written_version >= version.parse("0.7"):
                            num_vertices = row["num_vertices"]
                        else:
                            num_vertices = None  # li[:None] returns the entire list.
                        visit_polygons[obs_id] = afwGeom.Polygon(
                            [Point2D(vertex) for vertex in row["polygon_vertices"][:num_vertices]]
                        )

                for link_row in link_table:
                    cell_id = Index2D(link_row["cell_x"], link_row["cell_y"])
                    visit = link_row["visit"]
                    obs_id = ObservationIdentifiers(
                        instrument=header["INSTRUME"],
                        visit=visit,
                        detector=link_row["detector"],
                        day_obs=visit_dict[visit].day_obs,
                        physical_filter=visit_dict[visit].physical_filter,
                    )
                    if written_version >= version.parse("0.6"):
                        coadd_input = CoaddInputs(
                            overlaps_center=link_row["overlaps_center"],
                            overlap_fraction=link_row["overlap_fraction"],
                            unmasked_overlap_fraction=(
                                link_row["unmasked_overlap_fraction"]
                                if written_version >= version.parse("0.9")
                                else link_row["overlap_fraction"]
                            ),
                            weight=link_row["weight"],
                            psf_shape=afwGeom.Quadrupole(
                                ixx=link_row["psf_shape_ixx"],
                                iyy=link_row["psf_shape_iyy"],
                                ixy=link_row["psf_shape_ixy"],
                            ),
                            psf_shape_flag=link_row["psf_shape_flag"],
                        )

                    if cell_id in inputs:
                        inputs[cell_id][obs_id] = coadd_input
                    else:
                        inputs[cell_id] = {obs_id: coadd_input}
            else:
                logger.info(
                    "Cell inputs are available for VERSION=0.3 or later. The file provided has ",
                    "VERSION = %s",
                    written_version,
                )

            try:
                aperture_correction_hdu = hdu_list[hdu_list.index_of("APCORR")].data
                if len(aperture_correction_hdu) < len(data):
                    logger.warning("Aperture correction map is not available for all cells.")
                aperture_correction_grid = self._readApCorr(aperture_correction_hdu, grid_shape)
            except KeyError:
                if written_version >= version.parse("0.4"):
                    logger.warning("Unable to read aperture correction map from the file.")
                # Create an empty grid container regardless.
                aperture_correction_grid = GridContainer[SingleCellCoaddApCorrMap](shape=grid_shape)

            common = CommonComponents(
                units=CoaddUnits(coadd_units),
                wcs=wcs,
                band=header["FILTER"],
                identifiers=PatchIdentifiers(
                    skymap=header["SKYMAP"],
                    tract=header["TRACT"],
                    patch=Index2D(x=header["PATCH_X"], y=header["PATCH_Y"]),
                    band=header["FILTER"],
                ),
                visit_polygons=visit_polygons,
            )

            coadd = MultipleCellCoadd(
                (
                    self._readSingleCellCoadd(
                        data=data[row_id],
                        header=header,
                        common=common,
                        inputs=inputs.get(
                            Index2D(int(data[row_id]["cell_id"][0]), int(data[row_id]["cell_id"][1])),
                            {},
                        ),
                        outer_cell_size=outer_cell_size,
                        psf_image_size=psf_image_size,
                        inner_cell_size=grid_cell_size,
                        mask_plane_dict=mask_plane_dict,
                        aperture_correction_map=aperture_correction_grid.get(
                            Index2D(
                                data[row_id]["cell_id"][0].tolist(),
                                data[row_id]["cell_id"][1].tolist(),
                            ),
                            EMPTY_AP_CORR_MAP,
                        ),
                    )
                    for row_id in range(len(data))
                ),
                grid=grid,
                outer_cell_size=outer_cell_size,
                psf_image_size=psf_image_size,
                inner_bbox=inner_bbox,
                common=common,
            )

        return coadd

    @staticmethod
    def _readSingleCellCoadd(
        data: Mapping[str, Any],
        common: CommonComponents,
        header: Mapping[str, Any],
        *,
        inputs: Mapping[ObservationIdentifiers, CoaddInputs],
        outer_cell_size: Extent2I,
        inner_cell_size: Extent2I,
        psf_image_size: Extent2I,
        mask_plane_dict: Mapping[str, int] | None,
        aperture_correction_map: SingleCellCoaddApCorrMap = EMPTY_AP_CORR_MAP,
    ) -> SingleCellCoadd:
        """Read a coadd from a FITS file.

        Parameters
        ----------
        data : `Mapping`
            The data from the FITS file. Usually, a single row from the binary
            table representation.
        common : `CommonComponents`
            The common components of the coadd.
        header : `Mapping`
            The header of the FITS file as a dictionary.
        inputs : `Mapping` [`ObservationIdentifiers`, `CoaddInputs`]
            A mapping of ObservationIdentifiers that contributed to this cell
            to their corresponding CoaddInputs.
        outer_cell_size : `Extent2I`
            The size of the outer cell.
        psf_image_size : `Extent2I`
            The size of the PSF image.
        inner_cell_size : `Extent2I`
            The size of the inner cell.
        mask_plane_dict: `Mapping[str, int]` | None
            A mapping defining the mask planes to their bit value.
        aperture_correction_map : `Mapping` [`str`, `float`], optional
            Mapping of algorithm name to aperture correction value.
            If None, no aperture correction is applied.

        Returns
        -------
        coadd : `SingleCellCoadd`
            The coadd read from the file.
        """
        buffer = (outer_cell_size - inner_cell_size) // 2

        n_noise_realizations = header.get("NNOISE", 0)

        psf = ImageD(
            array=data["psf"].astype(np.float64),
            xy0=(-(psf_image_size // 2)).asPoint(),  # integer division and negation do not commute.
        )  # use the variable
        xy0 = Point2I(
            inner_cell_size.x * data["cell_id"][0] - buffer.x + header["GRMIN1"],
            inner_cell_size.y * data["cell_id"][1] - buffer.y + header["GRMIN2"],
        )

        # Parse the mask array carefully, accounting for a change in
        # the definitions.
        mask = afwImage.Mask(
            bbox=Box2I(corner=xy0, dimensions=Extent2I(outer_cell_size.x, outer_cell_size.y)),
            initialValue=0,
        )
        mask_array = data["mask"].astype(np.int32)
        if mask_plane_dict is not None:
            for mask_name, bit_value in mask_plane_dict.items():
                mask.array[(mask_array & 2**bit_value) > 0] |= afwImage.Mask.getPlaneBitMask(mask_name)
        else:
            mask.array[:, :] = mask_array

        try:
            maskfrac = data["maskfrac"]
            mask_fractions = ImageF(maskfrac.astype(np.float32), xy0=xy0)
        except KeyError:
            mask_fractions = None

        image_planes = OwnedImagePlanes(
            image=ImageF(
                data["image"].astype(np.float32),
                xy0=xy0,
            ),
            mask=mask,
            variance=ImageF(data["variance"].astype(np.float32), xy0=xy0),
            noise_realizations=[
                ImageF(data[f"noise_{n:02}"].astype(np.float32), xy0=xy0) for n in range(n_noise_realizations)
            ],
            mask_fractions=mask_fractions,
        )

        identifiers = CellIdentifiers(
            cell=Index2D(data["cell_id"][0], data["cell_id"][1]),
            skymap=common.identifiers.skymap,
            tract=common.identifiers.tract,
            patch=common.identifiers.patch,
            band=common.identifiers.band,
        )

        return SingleCellCoadd(
            outer=image_planes,
            psf=psf,
            inner_bbox=Box2I(
                corner=Point2I(
                    inner_cell_size.x * data["cell_id"][0] + header["GRMIN1"],
                    inner_cell_size.y * data["cell_id"][1] + header["GRMIN2"],
                ),
                dimensions=inner_cell_size,
            ),
            common=common,
            identifiers=identifiers,
            inputs=inputs,
            aperture_correction_map=aperture_correction_map,
        )

    def readWcs(self) -> afwGeom.SkyWcs:
        """Read the WCS information from the FITS file.

        Returns
        -------
        wcs : `~lsst.afw.geom.SkyWcs`
            The WCS information read from the FITS file.
        """
        # Read in WCS
        ps = PropertySet()
        with fits.open(self.filename) as hdu_list:
            ps.update(hdu_list[0].header)
        wcs = afwGeom.makeSkyWcs(ps)
        return wcs

    def _readApCorr(
        self, aperture_correction_hdu: fits.fitsrec.FITS_rec, grid_shape: Index2D
    ) -> GridContainer[SingleCellCoaddApCorrMap]:
        """Read the aperture correction map from the FITS file."""
        column_names = aperture_correction_hdu.names
        column_names.remove("x")
        column_names.remove("y")

        gc = GridContainer[SingleCellCoaddApCorrMap](shape=grid_shape)
        for row_idx in range(len(aperture_correction_hdu)):
            cell_id = Index2D(
                x=aperture_correction_hdu["x"][row_idx], y=aperture_correction_hdu["y"][row_idx]
            )
            ap_corr_map_dict = {name: float(aperture_correction_hdu[name][row_idx]) for name in column_names}
            gc[cell_id] = frozendict(ap_corr_map_dict)

        return gc


def to_numpy_record(ap_corr_map: Mapping[str, float], xy: Index2D, dtypes: DTypeLike) -> np.record:
    """Convert the aperture correction map to a numpy record with
    appropriate data types.

    Parameters
    ----------
    ap_corr_map: `Mapping` [`str`, `float`]
        Aperture correction values for each algorithm
    xy: `~lsst.skymap.Index2D`
        An object identifying the cell
    dtypes: `~numpy.typing.DTypeLike`
        An iterable of tuples describing the name and data type. It must
        contain ("x", int) and ("y", int) to accommodate ``xy``.

    Returns
    -------
    record : `np.record`
        Per-cell aperture correction map as a record. Fields that are not in
        ``ap_corr_map`` are NaN.
    """
    record = np.recarray((1,), dtype=dtypes)[0]
    for field_name in record.dtype.names:
        if field_name not in ("x", "y"):
            record[field_name] = ap_corr_map.get(field_name, np.nan)

    record["x"] = xy.x
    record["y"] = xy.y

    return record


def writeMultipleCellCoaddAsFits(
    multiple_cell_coadd: MultipleCellCoadd,
    filename: str,
    overwrite: bool = False,
    metadata: PropertySet | None = None,
) -> fits.HDUList:
    """Write a MultipleCellCoadd object to a FITS file.

    Parameters
    ----------
    multiple_cell_coadd : `MultipleCellCoadd`
        The multiple cell coadd to write to a FITS file.
    filename : `str`
        The name of the file to write to.
    overwrite : `bool`, optional
        Whether to overwrite the file if it already exists?
    metadata : `~lsst.daf.base.PropertySet`, optional
        Additional metadata to write to the FITS file.

    Returns
    -------
    hdu_list : `~astropy.io.fits.HDUList`
        The FITS file as an HDUList.

    Notes
    -----
    Changes to this function that modify the way the file is written to disk
    must be accompanied with a change to FILE_FORMAT_VERSION.
    """
    # Create metadata tables:
    # 1. Visit table containing information about the visits.
    # 2. Cell table containing info about the visit+detector for each cell.
    visit_records: list[Any] = []
    cell_records: list[Any] = []
    instrument_set = set()
    for cell_id, single_cell_coadd in multiple_cell_coadd.cells.items():
        for observation_id, coadd_input in single_cell_coadd.inputs.items():
            visit_records.append(
                (observation_id.visit, observation_id.physical_filter, observation_id.day_obs)
            )
            cell_records.append(
                (
                    cell_id.x,
                    cell_id.y,
                    observation_id.visit,
                    observation_id.detector,
                    coadd_input.overlaps_center,
                    coadd_input.overlap_fraction,
                    coadd_input.unmasked_overlap_fraction,
                    coadd_input.weight,
                    coadd_input.psf_shape.getIxx(),
                    coadd_input.psf_shape.getIyy(),
                    coadd_input.psf_shape.getIxy(),
                    coadd_input.psf_shape_flag,
                )
            )
            instrument_set.add(observation_id.instrument)

    assert len(instrument_set) == 1, "All cells must have the same instrument."
    instrument = instrument_set.pop()

    # Create visit_summary equivalent table
    visit_column = fits.Column(
        name="visit",
        format="K",
        array=[obs_id.visit for obs_id in multiple_cell_coadd.common.visit_polygons],
    )
    detector_column = fits.Column(
        name="detector",
        format="I",
        array=[obs_id.detector for obs_id in multiple_cell_coadd.common.visit_polygons],
    )
    physical_filter_column = fits.Column(
        name="physical_filter",
        format="32A",
        array=[obs_id.physical_filter for obs_id in multiple_cell_coadd.common.visit_polygons],
    )
    day_obs_column = fits.Column(
        name="day_obs",
        format="K",
        array=[obs_id.day_obs for obs_id in multiple_cell_coadd.common.visit_polygons],
    )
    number_of_vertices = []
    polygon_vertices_array = []
    for obs_id, poly in multiple_cell_coadd.common.visit_polygons.items():
        # Polygons are closed, so the first and last vertices are the same.
        if (num_vertices := len(poly.getVertices())) > MAX_POLYGON_VERTICES + 1:
            logger.warning(
                "Visit %d, detector %d has a polygon with %d vertices. "
                "This geometry should be impossible for two intersecting "
                "convex quadrilaterals. Only the first %d will be stored in "
                "the FITS file.",
                obs_id.visit,
                obs_id.detector,
                num_vertices,
                MAX_POLYGON_VERTICES,
            )
        number_of_vertices.append(num_vertices)
        vertices = poly.getVertices() + poly.getVertices()
        vertices = vertices[:MAX_POLYGON_VERTICES]
        polygon_vertices_array.append(np.array(vertices))
    polygon_column = fits.Column(
        name="polygon_vertices",
        format=f"{2 * MAX_POLYGON_VERTICES}E",
        dim=f"(2,{MAX_POLYGON_VERTICES})",
        array=polygon_vertices_array,
    )
    number_of_vertices_column = fits.Column(
        name="num_vertices",
        format="I",
        array=number_of_vertices,
    )
    visit_summary_hdu = fits.BinTableHDU.from_columns(
        [
            visit_column,
            detector_column,
            physical_filter_column,
            day_obs_column,
            number_of_vertices_column,
            polygon_column,
        ],
        name="VISIT_SUMMARY",
    )
    visit_summary_hdu.header["POLYVERT"] = MAX_POLYGON_VERTICES

    visit_recarray = np.rec.fromrecords(
        recList=sorted(set(visit_records), key=lambda x: x[0]),  # Sort by visit.
        formats=None,  # formats has specified to please mypy. See numpy#26376.
        names=(
            "visit",
            "physical_filter",
            "day_obs",
        ),
    )
    cell_recarray = np.rec.fromrecords(
        recList=cell_records,
        formats=None,  # formats has specified to please mypy. See numpy#26376.
        names=(
            "cell_x",
            "cell_y",
            "visit",
            "detector",
            "overlaps_center",
            "overlap_fraction",
            "unmasked_overlap_fraction",
            "weight",
            "psf_shape_ixx",
            "psf_shape_iyy",
            "psf_shape_ixy",
            "psf_shape_flag",
        ),
    )

    visit_hdu = fits.BinTableHDU.from_columns(visit_recarray, name="VISIT")
    cell_hdu = fits.BinTableHDU.from_columns(cell_recarray, name="CELL")

    cell_id = fits.Column(
        name="cell_id",
        format="2I",
        array=[cell.identifiers.cell for cell in multiple_cell_coadd.cells.values()],
    )

    image_array = [cell.outer.image.array for cell in multiple_cell_coadd.cells.values()]
    unit_array = [cell.common.units.name for cell in multiple_cell_coadd.cells.values()]
    image = fits.Column(
        name="image",
        unit=unit_array[0],
        format=f"{image_array[0].size}E",
        dim=f"({image_array[0].shape[1]}, {image_array[0].shape[0]})",
        array=image_array,
    )

    mask_array = [cell.outer.mask.array for cell in multiple_cell_coadd.cells.values()]
    mask = fits.Column(
        name="mask",
        format=f"{mask_array[0].size}J",
        dim=f"({mask_array[0].shape[1]}, {mask_array[0].shape[0]})",
        array=mask_array,
    )
    # Add in mask bit definitions as its own table.
    mask_definition_table = Table(names=("MASK_NAME", "BIT_VALUE"), dtype=(str, np.uint32))
    for name, value in multiple_cell_coadd.cells.arbitrary.outer.mask.getMaskPlaneDict().items():
        mask_definition_table.add_row((name, value))
    mask_definition_hdu = fits.BinTableHDU.from_columns(mask_definition_table.as_array(), name="MASKDEF")

    variance_array = [cell.outer.variance.array for cell in multiple_cell_coadd.cells.values()]
    variance = fits.Column(
        name="variance",
        format=f"{variance_array[0].size}E",
        dim=f"({variance_array[0].shape[1]}, {variance_array[0].shape[0]})",
        array=variance_array,
    )

    psf_array = [cell.psf_image.array for cell in multiple_cell_coadd.cells.values()]
    psf = fits.Column(
        name="psf",
        format=f"{psf_array[0].size}D",
        dim=f"({psf_array[0].shape[1]}, {psf_array[0].shape[0]})",
        array=[cell.psf_image.array for cell in multiple_cell_coadd.cells.values()],
    )

    columns = [cell_id, image, mask, variance, psf]
    maskfrac_array = [
        cell.outer.mask_fractions.array
        for cell in multiple_cell_coadd.cells.values()
        if cell.outer.mask_fractions
    ]
    if maskfrac_array:
        maskfrac = fits.Column(
            name="maskfrac",
            format=f"{maskfrac_array[0].size}E",
            dim=f"({maskfrac_array[0].shape[1]}, {maskfrac_array[0].shape[0]})",
            array=maskfrac_array,
        )
        columns.append(maskfrac)

    n_noise_realizations = multiple_cell_coadd.n_noise_realizations
    for n in range(n_noise_realizations):
        noise_array = [cell.outer.noise_realizations[n].array for cell in multiple_cell_coadd.cells.values()]
        columns.append(
            fits.Column(
                name=f"noise_{n:02}",
                format=f"{noise_array[0].size}E",
                dim=f"({noise_array[0].shape[1]}, {noise_array[0].shape[0]})",
                array=noise_array,
            )
        )

    if multiple_cell_coadd.cells.arbitrary.aperture_correction_map:
        apcorr_fields: set[str] = set()
        for cell in multiple_cell_coadd.cells.values():
            if cell.aperture_correction_map:
                apcorr_fields.update(cell.aperture_correction_map)
        dtypes = [("x", int), ("y", int)] + [(key, float) for key in apcorr_fields]
        aperture_correction_recarray = np.rec.fromrecords(
            recList=[
                to_numpy_record(cell.aperture_correction_map, cell.identifiers.cell, dtypes)
                for cell in multiple_cell_coadd.cells.values()
                if cell.aperture_correction_map
            ],
            dtype=dtypes,
        )
        aperture_correction_hdu = fits.BinTableHDU.from_columns(aperture_correction_recarray, name="APCORR")
    else:
        aperture_correction_hdu = None

    col_defs = fits.ColDefs(columns)
    hdu = fits.BinTableHDU.from_columns(col_defs)

    grid_cell_size = multiple_cell_coadd.grid.cell_size
    grid_shape = multiple_cell_coadd.grid.shape
    grid_min = multiple_cell_coadd.grid.bbox.getMin()
    grid_cards = {
        "GRCELL1": grid_cell_size.x,
        "GRCELL2": grid_cell_size.y,
        "GRSHAPE1": grid_shape.x,
        "GRSHAPE2": grid_shape.y,
        "GRMIN1": grid_min.x,
        "GRMIN2": grid_min.y,
    }
    hdu.header.extend(grid_cards)

    outer_cell_size_cards = {
        "OCELL1": multiple_cell_coadd.outer_cell_size.x,
        "OCELL2": multiple_cell_coadd.outer_cell_size.y,
    }
    hdu.header.extend(outer_cell_size_cards)

    psf_image_size_cards = {
        "PSFSIZE1": multiple_cell_coadd.psf_image_size.x,
        "PSFSIZE2": multiple_cell_coadd.psf_image_size.y,
    }
    hdu.header.extend(psf_image_size_cards)

    inner_bbox_cards = {
        "INBBOX11": multiple_cell_coadd.inner_bbox.minX,
        "INBBOX12": multiple_cell_coadd.inner_bbox.minY,
        "INBBOX21": multiple_cell_coadd.inner_bbox.maxX,
        "INBBOX22": multiple_cell_coadd.inner_bbox.maxY,
    }
    hdu.header.extend(inner_bbox_cards)

    wcs = multiple_cell_coadd.common.wcs
    wcs_cards = wcs.getFitsMetadata().toDict()
    primary_hdu = fits.PrimaryHDU()
    primary_hdu.header.extend(wcs_cards)

    hdu.header["VERSION"] = FILE_FORMAT_VERSION
    hdu.header["TUNIT2"] = multiple_cell_coadd.common.units.name
    hdu.header["TUNIT4"] = multiple_cell_coadd.common.units.name + "**2"
    # This assumed to be the same as multiple_cell_coadd.common.identifers.band
    # See DM-38843.
    hdu.header["INSTRUME"] = instrument
    hdu.header["FILTER"] = multiple_cell_coadd.common.band
    hdu.header["SKYMAP"] = multiple_cell_coadd.common.identifiers.skymap
    hdu.header["TRACT"] = multiple_cell_coadd.common.identifiers.tract
    hdu.header["PATCH_X"] = multiple_cell_coadd.common.identifiers.patch.x
    hdu.header["PATCH_Y"] = multiple_cell_coadd.common.identifiers.patch.y
    hdu.header["NNOISE"] = n_noise_realizations

    if metadata is not None:
        hdu.header.extend(metadata.toDict())

    hdu_list = fits.HDUList([primary_hdu, hdu, cell_hdu, visit_hdu, mask_definition_hdu, visit_summary_hdu])
    if aperture_correction_hdu:
        hdu_list.append(aperture_correction_hdu)

    hdu_list.writeto(filename, overwrite=overwrite, checksum=True)

    return hdu_list
