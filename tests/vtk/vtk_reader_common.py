#!/usr/bin/env python3
"""Small shared helpers for tests that use the optional VTK Python reader."""

from __future__ import annotations

from pathlib import Path
from typing import Any

_VTK_IMPORT_ERROR: BaseException | None = None

try:
    from vtkmodules.vtkCommonCore import vtkVersion
    from vtkmodules.vtkIOXML import vtkXMLImageDataReader, vtkXMLStructuredGridReader
except (ImportError, OSError) as exc:  # The optional wheel may also miss a shared library.
    _VTK_IMPORT_ERROR = exc


class VTKUnavailable(RuntimeError):
    """Raised when the explicitly selected Python cannot load VTK."""


class ReaderError(RuntimeError):
    """Raised when a VTK XML reader reports an error or returns invalid output."""


class ErrorObserver:
    """Collect VTK ErrorEvent callbacks without relying on console diagnostics."""

    def __init__(self) -> None:
        self.messages: list[str] = []

    def __call__(self, _object: Any, event: str, message: str | None = None) -> None:
        self.messages.append(message or event)


def require_vtk() -> None:
    if _VTK_IMPORT_ERROR is not None:
        raise VTKUnavailable(
            "the selected Python interpreter cannot import vtkmodules: "
            f"{_VTK_IMPORT_ERROR}"
        )


def vtk_version() -> str:
    require_vtk()
    return vtkVersion.GetVTKVersion()


def read_xml_dataset(path: Path, expected_class: str) -> Any:
    """Read one VTI/VTS file and reject reader errors and type mismatches."""

    require_vtk()
    suffix = path.suffix.lower()
    if suffix == ".vti":
        reader = vtkXMLImageDataReader()
    elif suffix == ".vts":
        reader = vtkXMLStructuredGridReader()
    else:
        raise ReaderError(f"unsupported VTK XML suffix for {path}")

    observer = ErrorObserver()
    reader.AddObserver("ErrorEvent", observer)
    reader.SetFileName(str(path))
    reader.Update()

    error_code = int(reader.GetErrorCode())
    if error_code != 0 or observer.messages:
        details = "; ".join(observer.messages) or "no ErrorEvent text"
        raise ReaderError(
            f"reader failed for {path}: error code {error_code}; {details}"
        )

    dataset = reader.GetOutput()
    if dataset is None or not dataset.IsA(expected_class):
        actual = "None" if dataset is None else dataset.GetClassName()
        raise ReaderError(f"{path}: expected {expected_class}, got {actual}")
    return dataset


def require_result_array(dataset: Any, path: Path, expected_points: int) -> Any:
    point_data = dataset.GetPointData()
    result = point_data.GetArray("Result")
    if result is None:
        raise ReaderError(f"{path}: missing PointData array 'Result'")
    if result.GetDataTypeAsString().lower() != "double":
        raise ReaderError(
            f"{path}: Result is {result.GetDataTypeAsString()}, expected double"
        )
    if result.GetNumberOfComponents() != 1:
        raise ReaderError(
            f"{path}: Result has {result.GetNumberOfComponents()} components, expected 1"
        )
    if result.GetNumberOfTuples() != expected_points:
        raise ReaderError(
            f"{path}: Result has {result.GetNumberOfTuples()} tuples, "
            f"expected {expected_points}"
        )
    return result
