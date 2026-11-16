"""Calibration standards: what each standard is and which measurements of it exist.

A campaign of standards is described by a TOML file kept with the data, never
in this package (layout in :meth:`CalibrationStandards.from_toml`). It is a
fixed description: no calibration levels, no choice of injections, no curves.
A calibration is one particular choice made on these measurements; several
can be derived from one description. This module reads the description, opens
each measurement with the reader its ``format`` names, and returns the
responses as one long table, the input of any calibration fit.
"""

from __future__ import annotations

import logging
import tomllib
from pathlib import Path
from typing import Any, Callable, Mapping, Optional, Union

import pandas as pd
from pydantic import BaseModel, ConfigDict, Field, model_validator

from lab_data_parser.chromatography.core import SPECIES_QUANTITIES, GCData
from lab_data_parser.naming.species.convention import ConventionLike, SpeciesConvention, get_convention

logger = logging.getLogger(__name__)

STANDARD_CONVENTION = "standard"
"""Value of ``species_convention`` that names the built-in convention."""

READERS: dict[str, Callable[[Path], GCData]] = {
    "ezchrom_rslt": GCData.from_ezchrom_rslt,
}
"""Measurement ``format`` -> reader. A new vendor adds its reader here."""

RESPONSE_COLUMNS: tuple[str, ...] = (
    "standard", "injection", "source_file", "detector", "species",
    "amount", "amount_unit", "response", "response_unit", "quantity", "analysis_source",
)


class Measurement(BaseModel):
    """The raw acquisitions of one standard."""

    model_config = ConfigDict(frozen=True, extra="forbid")

    path: Path
    format: str
    injections: Optional[int] = None


class Standard(BaseModel):
    """One calibration standard: a mixture of known composition and its measurement."""

    model_config = ConfigDict(frozen=True, extra="forbid")

    id: str
    name: str = ""
    composition: dict[str, float]
    balance: Optional[str] = None
    measurement: Optional[Measurement] = None
    notes: str = ""

    @model_validator(mode="after")
    def _check(self) -> "Standard":
        negative = {species: value for species, value in self.composition.items() if value < 0}
        if negative:
            raise ValueError(f"Standard '{self.id}': negative amounts {negative}")
        if self.balance is not None and self.balance not in self.composition:
            raise ValueError(f"Standard '{self.id}': balance '{self.balance}' is not in its composition")
        return self


class CalibrationStandards(BaseModel):
    """A campaign of calibration standards and their measurements.

    Species names are the canonical names of ``species_convention``; measured
    data are renamed with the same convention before matching. Without a
    convention, names must match exactly.
    """

    model_config = ConfigDict(frozen=True, arbitrary_types_allowed=True)

    root: Path  # the measurement root: measurement paths are relative to it
    standards: dict[str, Standard]
    composition_unit: str = "%"
    species_convention: Optional[SpeciesConvention] = None
    retention_time: dict[str, dict[str, float]] = Field(default_factory=dict)
    info: dict[str, Any] = Field(default_factory=dict)

    @model_validator(mode="after")
    def _check_names(self) -> "CalibrationStandards":
        if self.species_convention is None:
            return self
        names = {species for standard in self.standards.values() for species in standard.composition}
        names |= {species for table in self.retention_time.values() for species in table}
        not_canonical = sorted(name for name in names if self.species_convention.get_canonical(name, "none") != name)
        if not_canonical:
            raise ValueError(f"Not canonical names of convention '{self.species_convention.name}': {not_canonical}")
        return self

    @classmethod
    def from_toml(cls, path: Union[str, Path], convention: ConventionLike = None) -> "CalibrationStandards":
        """Read a description of calibration standards.

        Layout::

            measurement_root = "<folder>"     # optional, relative to the file; default: the file's folder
            species_convention = "standard"   # or a JSON path relative to the file; absent: exact names
            composition_unit = "%"
            ...                               # any other top-level key is kept in ``info``

            [retention_time_min.<detector>]   # optional
            <species> = <min>

            [standards.<id>]
            name = "..."
            balance = "<species>"             # optional
            composition = { <species> = <amount>, ... }
            measurement = { path = "<relative to measurement_root>", format = "<key of READERS>", injections = <n> }
            notes = "..."                     # optional

        Parameters
        ----------
        path : str or Path
            The TOML file.
        convention : None, str, Path, dict or SpeciesConvention, optional
            Overrides the file's ``species_convention``.

        Returns
        -------
        CalibrationStandards
            Standards in file order, retention times in s.

        Raises
        ------
        ValueError
            If a name is not canonical in the convention, a balance species is
            missing from its composition, or an amount is negative.
        """
        path = Path(path)
        with path.open("rb") as handle:
            content = tomllib.load(handle)
        named = content.pop("species_convention", None)
        measurement_root = content.pop("measurement_root", None)
        if convention is not None:
            resolved: Optional[SpeciesConvention] = get_convention(convention)
        elif named is None:
            resolved = None
        elif named == STANDARD_CONVENTION:
            resolved = get_convention(None)
        else:
            resolved = get_convention(path.parent / named)
        standards = {key: Standard(id=key, **value) for key, value in content.pop("standards", {}).items()}
        retention_time = {
            detector: {species: minutes * 60.0 for species, minutes in table.items()}
            for detector, table in content.pop("retention_time_min", {}).items()
        }
        return cls(
            root=(path.parent / measurement_root).resolve() if measurement_root else path.parent, standards=standards, composition_unit=content.pop("composition_unit", "%"),
            species_convention=resolved, retention_time=retention_time, info=content,
        )

    @property
    def ids(self) -> list[str]:
        """Identifiers of the standards, in file order."""
        return list(self.standards)

    def get_composition(self, standard: str) -> dict[str, float]:
        """Return the composition of one standard, in ``composition_unit``.

        Parameters
        ----------
        standard : str
            Identifier of the standard.

        Returns
        -------
        dict[str, float]
            Species -> amount.
        """
        return dict(self.standards[standard].composition)

    def get_measurement_path(self, standard: str) -> Path:
        """Return the absolute path of a standard's measurement.

        Parameters
        ----------
        standard : str
            Identifier of the standard.

        Returns
        -------
        Path
            Resolved against ``measurement_root`` (default: the folder of the description).

        Raises
        ------
        KeyError
            If the standard has no measurement.
        """
        measurement = self.standards[standard].measurement
        if measurement is None:
            raise KeyError(f"Standard '{standard}' has no measurement.")
        return self.root / measurement.path

    def load(self, standard: str) -> GCData:
        """Read the measurement of one standard, species renamed to the convention.

        Parameters
        ----------
        standard : str
            Identifier of the standard.

        Returns
        -------
        GCData
            Its injections, with ``attrs["calibration_standard"]`` set.

        Raises
        ------
        KeyError
            If the standard has no measurement or its ``format`` has no reader.
        ValueError
            If the number of injections differs from the description.
        """
        path = self.get_measurement_path(standard)
        measurement = self.standards[standard].measurement
        if measurement.format not in READERS:
            raise KeyError(f"No reader for format '{measurement.format}'; known: {sorted(READERS)}")
        data = READERS[measurement.format](path)
        if measurement.injections is not None and data.n_injections != measurement.injections:
            raise ValueError(
                f"Standard '{standard}': {data.n_injections} injections read, {measurement.injections} described"
            )
        if self.species_convention is not None:
            data = data.rename_species(self.species_convention)
        ds = data.ds.copy()
        ds.attrs["calibration_standard"] = standard
        return GCData(ds=ds)

    def load_all(self) -> dict[str, GCData]:
        """Read the measurements of every standard that has one.

        Returns
        -------
        dict[str, GCData]
            Keyed by standard, in file order.
        """
        return {key: self.load(key) for key, standard in self.standards.items() if standard.measurement is not None}

    def response_table(self, data: Optional[Mapping[str, GCData]] = None, quantity: str = "area") -> pd.DataFrame:
        """Return the response of every species of every standard in every injection.

        Parameters
        ----------
        data : mapping of str to GCData, optional
            Measurements keyed by standard, e.g. from :meth:`load_all` or an
            own integration of them. ``None`` (default) reads them all.
        quantity : {"area", "height", "amount"}, optional
            Which stored quantity is the response (default is "area").

        Returns
        -------
        pandas.DataFrame
            One row per standard, injection, detector and species of the
            standard's composition, columns :data:`RESPONSE_COLUMNS`. A
            species measured on two detectors has a row for each; a species
            found on none is left out with a warning.

        Raises
        ------
        ValueError
            If ``quantity`` is unknown or a measurement has no species results.
        """
        if quantity not in SPECIES_QUANTITIES:
            raise ValueError(f"quantity must be one of {SPECIES_QUANTITIES}")
        data = self.load_all() if data is None else data
        rows = []
        for standard, measurement in data.items():
            composition = self.get_composition(standard)
            ds = measurement.ds
            if quantity not in ds:
                raise ValueError(f"Standard '{standard}' has no species results.")
            sources = (ds.coords["source_file"].values.tolist() if "source_file" in ds.coords
                       else [""] * measurement.n_injections)
            pairs = zip(ds.coords["species_detector"].values.tolist(), ds.coords["species_name"].values.tolist())
            found = set()
            for column, (detector, species) in enumerate(pairs):
                if species not in composition:
                    continue
                found.add(species)
                for position, injection in enumerate(measurement.injection.tolist()):
                    rows.append(dict(
                        standard=standard, injection=int(injection), source_file=str(sources[position]),
                        detector=str(detector), species=species, amount=composition[species],
                        amount_unit=self.composition_unit, response=float(ds[quantity].values[position, column]),
                        response_unit=ds[quantity].attrs.get("unit", ""), quantity=quantity,
                        analysis_source=ds.attrs.get("analysis_source", ""),
                    ))
            missing = sorted(set(composition) - found)
            if missing:
                logger.warning(f"Standard '{standard}': {missing} found on no detector; left out.")
        return pd.DataFrame(rows, columns=list(RESPONSE_COLUMNS)).astype(
            {"injection": int, "amount": float, "response": float}
        )
