# Based on ImzMLWriter from pyimzML (Apache License 2.0), modified.
"""Fast imzML writer for single spectra and whole batches.

- Arrays are written directly, without a copy per spectrum.
- The SHA-1 checksum of the ibd file is not computed; the file contains zeros instead.
- Statistics per spectrum (m/z range, base peak, TIC) are 0 as well, unless they are
  requested for spectra that are added one by one.
- Continuous mode writes the first m/z axis and does not compare those of later spectra.
- Values are not rounded before compression.
"""

from __future__ import print_function

import uuid as uuid_module
import zlib
from collections import namedtuple
from typing import Optional, List, Tuple, Union, Any
import numpy as np

from wheezy.template import Engine, CoreExtension, DictLoader
from pyimzml.compression import NoCompression, ZlibCompression

from massflow.tools.funs import strip_known_suffix

_Spectrum = namedtuple(
    "_Spectrum",
    "coords mz_len mz_offset mz_enc_len int_len int_offset int_enc_len mz_min mz_max mz_base int_base int_tic userParams",
)

IMZML_TEMPLATE = """\
@require(uuid, sha1sum, mz_data_type, int_data_type, run_id, spectra, mode, obo_codes, obo_names, mz_compression, int_compression, polarity, spec_type, scan_direction, scan_pattern, scan_type, line_scan_direction)
<?xml version="1.0" encoding="ISO-8859-1"?>
<mzML xmlns="http://psi.hupo.org/ms/mzml" xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance" xsi:schemaLocation="http://psi.hupo.org/ms/mzml http://psidev.info/files/ms/mzML/xsd/mzML1.1.0_idx.xsd" version="1.1">
  <cvList count="2">
    <cv uri="http://psidev.cvs.sourceforge.net/*checkout*/psidev/psi/psi-ms/mzML/controlledVocabulary/psi-ms.obo" fullName="Proteomics Standards Initiative Mass Spectrometry Ontology" id="MS" version="3.65.0"/>
    <cv uri="http://obo.cvs.sourceforge.net/*checkout*/obo/obo/ontology/phenotype/unit.obo" fullName="Unit Ontology" id="UO" version="12:10:2011"/>
  </cvList>

  <fileDescription>
    <fileContent>
      <cvParam cvRef="MS" accession="MS:1000579" name="MS1 spectrum" value=""/>
      @if spec_type=='centroid':
      <cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" value=""/>
      @elif spec_type=='profile':
      <cvParam cvRef="MS" accession="MS:1000128" name="profile spectrum" value=""/>
      @end
      <cvParam cvRef="IMS" accession="IMS:@obo_codes[mode]" name="@mode" value=""/>
      <cvParam cvRef="IMS" accession="IMS:1000080" name="universally unique identifier" value="@uuid"/>
      <cvParam cvRef="IMS" accession="IMS:1000091" name="ibd SHA-1" value="@sha1sum"/>
    </fileContent>
  </fileDescription>

  <referenceableParamGroupList count="4">
    <referenceableParamGroup id="mzArray">
      <cvParam cvRef="MS" accession="MS:@obo_codes[mz_compression]" name="@mz_compression" value=""/>
      <cvParam cvRef="MS" accession="MS:1000514" name="m/z array" unitCvRef="MS" unitAccession="MS:1000040" unitName="m/z"/>
      <cvParam cvRef="MS" accession="MS:@obo_codes[mz_data_type]" name="@mz_data_type" value=""/>
      <cvParam cvRef="IMS" accession="IMS:1000101" name="external data" value="true"/>
    </referenceableParamGroup>
    <referenceableParamGroup id="intensityArray">
      <cvParam cvRef="MS" accession="MS:@obo_codes[int_data_type]" name="@int_data_type" value=""/>
      <cvParam cvRef="MS" accession="MS:1000515" name="intensity array" unitCvRef="MS" unitAccession="MS:1000131" unitName="number of detector counts"/>
      <cvParam cvRef="MS" accession="MS:@obo_codes[int_compression]" name="@int_compression" value=""/>
      <cvParam cvRef="IMS" accession="IMS:1000101" name="external data" value="true"/>
    </referenceableParamGroup>
    <referenceableParamGroup id="scan1">
      <cvParam cvRef="MS" accession="MS:1000093" name="increasing m/z scan"/>
      <cvParam cvRef="MS" accession="MS:1000512" name="filter string" value=""/>
    </referenceableParamGroup>
    <referenceableParamGroup id="spectrum1">
      <cvParam cvRef="MS" accession="MS:1000579" name="MS1 spectrum" value=""/>
      <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="0"/>
      @if spec_type=='centroid':
      <cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" value=""/>
      @elif spec_type=='profile':
      <cvParam cvRef="MS" accession="MS:1000128" name="profile spectrum" value=""/>
      @end
      @if polarity=='positive':
      <cvParam cvRef="MS" accession="MS:1000130" name="positive scan" value=""/>
      @elif polarity=='negative':
      <cvParam cvRef="MS" accession="MS:1000129" name="negative scan" value=""/>
      @end
    </referenceableParamGroup>
  </referenceableParamGroupList>

  <softwareList count="1">
    <software id="pyimzml" version="0.0001">
      <cvParam cvRef="MS" accession="MS:1000799" name="custom unreleased software tool" value="pyimzml exporter"/>
    </software>
  </softwareList>

  <scanSettingsList count="1">
    <scanSettings id="scanSettings1">
      <cvParam cvRef="IMS" accession="IMS:@obo_codes[scan_direction]" name="@obo_names[scan_direction]" value=""/>
      <cvParam cvRef="IMS" accession="IMS:@obo_codes[scan_pattern]" name="@obo_names[scan_pattern]" value=""/>
      <cvParam cvRef="IMS" accession="IMS:@obo_codes[scan_type]" name="@obo_names[scan_type]" value=""/>
      <cvParam cvRef="IMS" accession="IMS:@obo_codes[line_scan_direction]" name="@obo_names[line_scan_direction]" value=""/>
      <cvParam cvRef="IMS" accession="IMS:1000042" name="max count of pixels x" value="@{(max(s.coords[0] for s in spectra))!!s}"/>
      <cvParam cvRef="IMS" accession="IMS:1000043" name="max count of pixels y" value="@{(max(s.coords[1] for s in spectra))!!s}"/>
    </scanSettings>
  </scanSettingsList>

  <instrumentConfigurationList count="1">
    <instrumentConfiguration id="IC1">
    </instrumentConfiguration>
  </instrumentConfigurationList>

  <dataProcessingList count="1">
    <dataProcessing id="export_from_pyimzml">
      <processingMethod order="0" softwareRef="pyimzml">
        <cvParam cvRef="MS" accession="MS:1000530" name="file format conversion" value="Output to imzML"/>
      </processingMethod>
    </dataProcessing>
  </dataProcessingList>

  <run defaultInstrumentConfigurationRef="IC1" id="@run_id">
    <spectrumList count="@{len(spectra)!!s}" defaultDataProcessingRef="export_from_pyimzml">
      @for index, s in enumerate(spectra):
      <spectrum defaultArrayLength="0" id="spectrum=@{(index+1)!!s}" index="@{(index+1)!!s}">
        <referenceableParamGroupRef ref="spectrum1"/>
        <cvParam cvRef="MS" accession="MS:1000528" name="lowest observed m/z" value="@{s.mz_min!!s}" unitCvRef="MS" unitAccession="MS:1000040" unitName="m/z"/>
        <cvParam cvRef="MS" accession="MS:1000527" name="highest observed m/z" value="@{s.mz_max!!s}" unitCvRef="MS" unitAccession="MS:1000040" unitName="m/z"/>
        <cvParam cvRef="MS" accession="MS:1000504" name="base peak m/z" value="@{s.mz_base!!s}" unitCvRef="MS" unitAccession="MS:1000040" unitName="m/z"/>
        <cvParam cvRef="MS" accession="MS:1000505" name="base peak intensity" value="@{s.int_base!!s}" unitCvRef="MS" unitAccession="MS:1000131" unitName="number of detector counts"/>
        <cvParam cvRef="MS" accession="MS:1000285" name="total ion current" value="@{s.int_tic!!s}"/>
        <scanList count="1">
          <cvParam cvRef="MS" accession="MS:1000795" name="no combination"/>
          <scan>
            <referenceableParamGroupRef ref="scan1"/>
            <cvParam accession="IMS:1000050" cvRef="IMS" name="position x" value="@{s.coords[0]!!s}"/>
            <cvParam accession="IMS:1000051" cvRef="IMS" name="position y" value="@{s.coords[1]!!s}"/>
            @if len(s.coords) == 3:
            <cvParam accession="IMS:1000052" cvRef="IMS" name="position z" value="@{s.coords[2]!!s}"/>
            @end
            @if s.userParams:
                @for up in s.userParams:
                <userParam name="@up['name']" value="@up['value']"/> 
                @end
            @end
          </scan>
        </scanList>
        <binaryDataArrayList count="2">
          <binaryDataArray encodedLength="0">
            <referenceableParamGroupRef ref="mzArray"/>
            <cvParam accession="IMS:1000103" cvRef="IMS" name="external array length" value="@{s.mz_len!!s}"/>
            <cvParam accession="IMS:1000104" cvRef="IMS" name="external encoded length" value="@{s.mz_enc_len!!s}"/>
            <cvParam accession="IMS:1000102" cvRef="IMS" name="external offset" value="@{s.mz_offset!!s}"/>
            <binary/>
          </binaryDataArray>
          <binaryDataArray encodedLength="0">
            <referenceableParamGroupRef ref="intensityArray"/>
            <cvParam accession="IMS:1000103" cvRef="IMS" name="external array length" value="@{s.int_len!!s}"/>
            <cvParam accession="IMS:1000104" cvRef="IMS" name="external encoded length" value="@{s.int_enc_len!!s}"/>
            <cvParam accession="IMS:1000102" cvRef="IMS" name="external offset" value="@{s.int_offset!!s}"/>
            <binary/>
          </binaryDataArray>
        </binaryDataArrayList>
      </spectrum>
      @end
    </spectrumList>
  </run>
</mzML>
"""


PLACEHOLDER_SHA1 = "0" * 40
_MZ_COMPARE_CHUNK_SIZE = 64 * 1024


class ImzMLWriter:
    """Write spectra to an imzML/ibd pair, one by one or in batches.

    ``mode`` is "continuous" (one m/z axis for all spectra), "processed" (one per spectrum)
    or "auto". In auto mode equal m/z arrays are stored once, and the file is continuous if
    there is only one. ``compute_stats`` writes the m/z range, base peak and TIC of spectra
    added one by one; batches always get 0.
    """

    def __init__(
        self,
        output_filename: str,
        mz_dtype: np.dtype = np.float64,  # type: ignore
        intensity_dtype: np.dtype = np.float32,  # type: ignore
        mode: str = "auto",
        spec_type: str = "centroid",
        scan_direction: str = "top_down",
        line_scan_direction: str = "line_left_right",
        scan_pattern: str = "one_way",
        scan_type: str = "horizontal_line",
        mz_compression: Any = NoCompression(),
        intensity_compression: Any = NoCompression(),
        polarity: Optional[str] = None,
        compute_stats: bool = False,
    ):
        self.mz_dtype = np.dtype(mz_dtype)
        self.intensity_dtype = np.dtype(intensity_dtype)
        self.mode = mode
        self.spec_type = spec_type
        self.mz_compression = mz_compression
        self.intensity_compression = intensity_compression
        self.compute_stats = compute_stats

        # File path processing
        self.run_id = strip_known_suffix(output_filename)
        self.filename = self.run_id + ".imzML"
        self.ibd_filename = self.run_id + ".ibd"
        self._finished = False

        # Open files
        self.xml = open(self.filename, "w")  # pylint: disable=W1514
        self.ibd = open(self.ibd_filename, "w+b" if mode == "auto" else "wb")

        # UUID
        self.uuid = uuid_module.uuid4()

        # Scan parameters
        self.scan_direction = scan_direction
        self.scan_pattern = scan_pattern
        self.scan_type = scan_type
        self.line_scan_direction = line_scan_direction

        # Write UUID to ibd file header
        self.ibd.write(self.uuid.bytes)

        # Initialize template engine
        self.wheezy_engine = Engine(
            loader=DictLoader({"imzml": IMZML_TEMPLATE}), extensions=[CoreExtension()]
        )
        self.imzml_template = self.wheezy_engine.get_template("imzml")

        # Spectrum data list
        self.spectra: List[_Spectrum] = []

        # Continuous mode: Store position information of the first m/z array
        self.first_mz: Optional[Tuple[int, int, int]] = None

        # Auto mode retains every distinct m/z location, without retaining arrays.
        self._mz_index: dict[Tuple[int, bytes], List[Tuple[int, int, int]]] = {}
        self._mz_compare_buffer = bytearray()
        self._auto_has_multiple_mz = False
        self._auto_detected_mode: Optional[str] = None

        # Polarity setting
        self._set_polarity(polarity)

        # Pre-calculate dtype byte sizes
        self._mz_itemsize = self.mz_dtype.itemsize
        self._int_itemsize = self.intensity_dtype.itemsize

    @staticmethod
    def _np_type_to_name(dtype: np.dtype) -> str:
        """Convert numpy dtype to imzML specification name"""
        dtype = np.dtype(dtype)
        if dtype == np.float32:
            return "32-bit float"
        elif dtype == np.float64:
            return "64-bit float"
        elif dtype == np.int32:
            return "32-bit integer"
        elif dtype == np.int64:
            return "64-bit integer"
        else:
            raise ValueError(f"Unsupported dtype: {dtype}")

    def _set_polarity(self, polarity: Optional[str]) -> None:
        """Set polarity"""
        if polarity is None or polarity.lower() in ("positive", "negative"):
            self.polarity = polarity.lower() if polarity else None
        else:
            raise ValueError(
                f"Invalid polarity: {polarity}. Must be 'positive', 'negative', or None"
            )

    def _write_binary_fast(
        self, data: np.ndarray, target_dtype: np.dtype
    ) -> Tuple[int, int, int]:
        """
        Fast binary write - Core optimization method

        Optimization strategies:
        1. Use np.asarray instead of np.array to avoid unnecessary copying
        2. If dtype matches and array is C-contiguous, directly use data.data buffer
        3. Skip rounding operation in compression

        Returns: (offset, length, encoded_length)
        """
        offset = self.ibd.tell()

        # Smart type conversion: Create new array only when necessary
        if data.dtype != target_dtype:
            data = data.astype(target_dtype, copy=False)

        # Ensure C-contiguous (most numpy arrays already are)
        if not data.flags["C_CONTIGUOUS"]:
            data = np.ascontiguousarray(data)

        if isinstance(self.mz_compression, NoCompression):
            # Fast path: avoid allocating an intermediate bytes object.
            self.ibd.write(memoryview(data))
            return offset, len(data), data.nbytes

        # Compressed path
        raw_bytes = self.mz_compression.compress(data.tobytes())
        self.ibd.write(raw_bytes)
        return offset, len(data), len(raw_bytes)

    def _write_mz(self, mzs: np.ndarray) -> Tuple[int, int, int]:
        """Write m/z array"""
        return self._write_binary_fast(mzs, self.mz_dtype)

    def _get_previous_mz(self, mzs: np.ndarray) -> Tuple[int, int, int]:
        """Reuse an indexed m/z array only after comparing its stored bytes."""
        length = len(mzs)
        # Sample bytes keep NaN payloads and signed zero consistent with comparison.
        samples = b""
        if length:
            samples = b"".join(
                mzs[i].tobytes()
                for i in (0, length // 4, length // 2, 3 * length // 4, length - 1)
            )
        key = (length, samples)
        candidates = self._mz_index.get(key)

        if candidates is not None:
            write_offset = self.ibd.tell()
            data = memoryview(mzs).cast("B")
            try:
                for mz_data in candidates:
                    self.ibd.seek(mz_data[0])
                    if self._stored_mz_matches(data, mz_data[2]):
                        return mz_data
            finally:
                self.ibd.seek(write_offset)

        mz_data = self._write_mz(mzs)
        if self._mz_index:
            self._auto_has_multiple_mz = True
        if candidates is None:
            self._mz_index[key] = [mz_data]
        else:
            candidates.append(mz_data)
        return mz_data

    def _stored_mz_matches(self, data: memoryview, encoded_length: int) -> bool:
        """Compare the m/z block at the current file position in bounded chunks."""
        if not self._mz_compare_buffer:
            self._mz_compare_buffer = bytearray(_MZ_COMPARE_CHUNK_SIZE)
        buffer = self._mz_compare_buffer
        buffer_view = memoryview(buffer)

        if isinstance(self.mz_compression, ZlibCompression):
            return self._stored_zlib_mz_matches(data, encoded_length, buffer_view)
        if not isinstance(self.mz_compression, NoCompression):
            raise ValueError("Auto-mode m/z reuse supports NoCompression and ZlibCompression.")

        for start in range(0, len(data), len(buffer)):
            size = min(len(buffer), len(data) - start)
            if self.ibd.readinto(buffer_view[:size]) != size: # type: ignore
                raise EOFError("Incomplete m/z block in ibd file.")
            chunk = buffer if size == len(buffer) else buffer[:size]
            if chunk != data[start : start + size]:
                return False
        return True

    def _stored_zlib_mz_matches(
        self, data: memoryview, encoded_length: int, buffer: memoryview
    ) -> bool:
        """Limit both compressed input and decoded output to the comparison chunk size."""
        decoder = zlib.decompressobj()
        remaining = encoded_length
        start = 0
        pending: Union[bytes, memoryview] = b""
        while not decoder.eof:
            if not pending and remaining:
                size = min(len(buffer), remaining)
                if self.ibd.readinto(buffer[:size]) != size: # type: ignore
                    raise EOFError("Incomplete compressed m/z block in ibd file.")
                pending = buffer[:size]
                remaining -= size

            chunk = decoder.decompress(pending, len(buffer))
            pending = decoder.unconsumed_tail
            end = start + len(chunk)
            if bytearray(chunk) != data[start:end]:
                return False
            start = end
            if not chunk and not pending and not remaining and not decoder.eof:
                raise EOFError("Incomplete zlib stream in ibd file.")
        return start == len(data)

    def _write_intensities(self, intensities: np.ndarray) -> Tuple[int, int, int]:
        """Write intensity array"""
        offset = self.ibd.tell()

        # Smart type conversion
        if intensities.dtype != self.intensity_dtype:
            intensities = intensities.astype(self.intensity_dtype, copy=False)

        if not intensities.flags["C_CONTIGUOUS"]:
            intensities = np.ascontiguousarray(intensities)

        if isinstance(self.intensity_compression, NoCompression):
            # Fast path: avoid allocating an intermediate bytes object.
            self.ibd.write(memoryview(intensities))
            return offset, len(intensities), intensities.nbytes

        raw_bytes = self.intensity_compression.compress(intensities.tobytes())
        self.ibd.write(raw_bytes)
        return offset, len(intensities), len(raw_bytes)

    def _write_uncompressed_block(
        self, data: np.ndarray, target_dtype: np.dtype
    ) -> Tuple[int, np.ndarray]:
        """Write a contiguous ndarray block via memoryview and return start offset + normalized array."""
        if data.dtype != target_dtype:
            data = data.astype(target_dtype, copy=False)
        if not data.flags["C_CONTIGUOUS"]:
            data = np.ascontiguousarray(data)
        offset = self.ibd.tell()
        self.ibd.write(memoryview(data))
        return offset, data

    def add_spectrum(
        self,
        mzs: np.ndarray,
        intensities: np.ndarray,
        coords: Union[Tuple[int, int], Tuple[int, int, int]],
        userParams: Optional[List] = None,  # pylint: disable=C0103
    ) -> None:
        """
        Add a mass spectrum

        Parameters:
            mzs: m/z array
            intensities: Intensity array
            coords: Coordinates (x, y) or (x, y, z)
            userParams: User-defined parameter list
        """
        if userParams is None:
            userParams = []

        # Ensure numpy arrays
        if not isinstance(mzs, np.ndarray):
            mzs = np.asarray(mzs, dtype=self.mz_dtype)
        if not isinstance(intensities, np.ndarray):
            intensities = np.asarray(intensities, dtype=self.intensity_dtype)

        # Process m/z array based on mode
        if self.mode == "continuous":
            if self.first_mz is None:
                # First spectrum: write m/z array
                self.first_mz = self._write_mz(mzs)
            mz_offset, mz_len, mz_enc_len = self.first_mz

        elif self.mode == "processed":
            # Each spectrum has independent m/z
            mz_offset, mz_len, mz_enc_len = self._write_mz(mzs)

        elif self.mode == "auto":
            mzs = np.ascontiguousarray(mzs, dtype=self.mz_dtype)
            mz_offset, mz_len, mz_enc_len = self._get_previous_mz(mzs)
        else:
            raise ValueError(f"Unknown mode: {self.mode}")

        # Write intensity array
        int_offset, int_len, int_enc_len = self._write_intensities(intensities)

        # Calculate or skip statistics
        if self.compute_stats:
            mz_min = float(np.min(mzs))
            mz_max = float(np.max(mzs))
            ix_max = np.argmax(intensities)
            mz_base = float(mzs[ix_max]) if len(mzs) > 0 else 0.0
            int_base = float(intensities[ix_max]) if len(intensities) > 0 else 0.0
            int_tic = float(np.sum(intensities))
        else:
            # Use placeholder values - greatly improves performance
            mz_min = 0.0
            mz_max = 0.0
            mz_base = 0.0
            int_base = 0.0
            int_tic = 0.0

        # Create spectrum record
        s = _Spectrum(
            coords=coords,
            mz_len=mz_len,
            mz_offset=mz_offset,
            mz_enc_len=mz_enc_len,
            int_len=int_len,
            int_offset=int_offset,
            int_enc_len=int_enc_len,
            mz_min=mz_min,
            mz_max=mz_max,
            mz_base=mz_base,
            int_base=int_base,
            int_tic=int_tic,
            userParams=userParams,
        )
        self.spectra.append(s)

    def _update_auto_mode_from_flat(
        self,
        mz_flat: np.ndarray,
        lengths: np.ndarray
    ) -> None:
        """Detect mode based on flat array shapes - used for swap_flat_out2disk auto mode"""
        total_points = int(np.sum(lengths, dtype=np.int64))
        max_len = int(np.max(lengths))
        mz_size = int(mz_flat.size)

        if mz_size == total_points:
            detected_mode = "processed"
        elif mz_size == max_len and np.all(lengths == max_len):
            detected_mode = "continuous"
        else:
            raise ValueError(
                "Cannot infer auto mode from flat arrays: "
                f"mz_size={mz_size}, total_points={total_points}, max_len={max_len}."
            )

        if self._auto_detected_mode is None:
            self._auto_detected_mode = detected_mode
        elif self._auto_detected_mode != detected_mode:
            raise ValueError(
                "Inconsistent auto mode across batches: "
                f"previous={self._auto_detected_mode}, current={detected_mode}."
            )

    def swap_flat_out2disk(
        self,
        mz_flat: Optional[np.ndarray],
        intensity_flat: np.ndarray,
        lengths: np.ndarray,
        coords: np.ndarray,
        user_params_list: Optional[List[List]] = None,
    ) -> None:
        """
        Write a batch of spectra efficiently to disk via pre-computed flat arrays.

        Args:
            mz_flat: 1D array of total m/z values for the batch (processed) or shared m/z array (continuous).
            intensity_flat: 1D array of total intensity values for the batch.
            lengths: Number of points for each spectrum in the batch.
            coords: Array of spatial coordinates (x, y, [z]) for each spectrum.
            user_params_list: Optional list of userParams for each spectrum.
        """
        if len(lengths) == 0:
            return

        if mz_flat is None:
            raise ValueError("mz_flat cannot be None for swap_flat_out2disk")

        num_spectra = len(lengths)
        if user_params_list is None:
            user_params_list = [[] for _ in range(num_spectra)]

        if self.mode == "continuous":
            is_continuous = True
        elif self.mode == "processed":
            is_continuous = False
        else:
            if mz_flat is None:
                raise ValueError("mz_flat cannot be None for auto mode in swap_flat_out2disk")

            self._update_auto_mode_from_flat(mz_flat, lengths)

            is_continuous = self._auto_detected_mode == "continuous"

        mz_bytes_per_elem = self.mz_dtype.itemsize
        int_bytes_per_elem = self.intensity_dtype.itemsize

        cumulative_lengths = np.empty(num_spectra, dtype=np.int64)
        cumulative_lengths[0] = 0
        if num_spectra > 1:
            np.cumsum(lengths[:-1], dtype=np.int64, out=cumulative_lengths[1:])

        if is_continuous:
            # Continuous mode
            if getattr(self, "first_mz", None) is None:
                if mz_flat is None:
                    raise ValueError(
                        "mz_flat cannot be None for first spectrum in continuous mode")
                # Write shared m/z array exactly once
                self.first_mz = self._write_binary_fast(mz_flat, self.mz_dtype)

            first_mz = self.first_mz
            if first_mz is None:
                raise ValueError("first_mz is unexpectedly None in continuous mode")
            mz_offset_shared, mz_len_shared, mz_enc_len_shared = first_mz
            mz_offsets = np.full(num_spectra, mz_offset_shared, dtype=np.int64)
            mz_lens = np.full(num_spectra, mz_len_shared, dtype=np.int64)
            mz_enc_lens = np.full(num_spectra, mz_enc_len_shared, dtype=np.int64)

            # intensities logic
            int_start_offset, intensity_flat = self._write_uncompressed_block(intensity_flat, self.intensity_dtype)

            int_offsets = int_start_offset + cumulative_lengths * int_bytes_per_elem
            int_lens = lengths
            int_enc_lens = int_lens * int_bytes_per_elem

        else:
            # Processed / auto mode
            if mz_flat is None:
                raise ValueError(
                    "mz_flat cannot be None for processed data in swap_flat_out2disk"
                )

            mz_start_offset, mz_flat = self._write_uncompressed_block(
                mz_flat, self.mz_dtype
            )

            mz_offsets = mz_start_offset + cumulative_lengths * mz_bytes_per_elem
            mz_lens = lengths
            mz_enc_lens = mz_lens * mz_bytes_per_elem

            # Write all intensity data at once
            int_start_offset, intensity_flat = self._write_uncompressed_block(
                intensity_flat, self.intensity_dtype
            )
            int_offsets = int_start_offset + cumulative_lengths * int_bytes_per_elem
            int_lens = lengths
            int_enc_lens = int_lens * int_bytes_per_elem

        # Skip computing stats to stick to max IO perf strategy
        for i in range(num_spectra):
            s = _Spectrum(
                coords=tuple(coords[i]),
                mz_len=mz_lens[i],
                mz_offset=mz_offsets[i],
                mz_enc_len=mz_enc_lens[i],
                int_len=int_lens[i],
                int_offset=int_offsets[i],
                int_enc_len=int_enc_lens[i],
                mz_min=0,
                mz_max=0,
                mz_base=0,
                int_base=0,
                int_tic=0,
                userParams=user_params_list[i],
            )
            self.spectra.append(s)

    def _write_xml(self) -> None:
        """Write imzML XML file"""
        # The following variables are passed to the template engine via locals(), Pylint cannot recognize
        # pylint: disable=W0641
        spectra = self.spectra
        mz_data_type = self._np_type_to_name(self.mz_dtype)
        int_data_type = self._np_type_to_name(self.intensity_dtype)

        obo_codes = {
            "32-bit integer": "1000519",
            "16-bit float": "1000520",
            "32-bit float": "1000521",
            "64-bit integer": "1000522",
            "64-bit float": "1000523",
            "continuous": "1000030",
            "processed": "1000031",
            "zlib compression": "1000574",
            "no compression": "1000576",
            "line_bottom_up": "1000492",
            "line_left_right": "1000491",
            "line_right_left": "1000490",
            "line_top_down": "1000493",
            "bottom_up": "1000400",
            "left_right": "1000402",
            "right_left": "1000403",
            "top_down": "1000401",
            "meandering": "1000410",
            "one_way": "1000411",
            "random_access": "1000412",
            "horizontal_line": "1000480",
            "vertical_line": "1000481",
        }
        obo_names = {
            "line_bottom_up": "linescan bottom up",
            "line_left_right": "linescan left right",
            "line_right_left": "linescan right left",
            "line_top_down": "linescan top down",
            "bottom_up": "bottom up",
            "left_right": "left right",
            "right_left": "right left",
            "top_down": "top down",
            "meandering": "meandering",
            "one_way": "one way",
            "random_access": "random access",
            "horizontal_line": "horizontal line scan",
            "vertical_line": "vertical line scan",
        }

        uuid = ("{%s}" % self.uuid).upper()
        sha1sum = PLACEHOLDER_SHA1  # 使用固定占位符，跳过计算
        run_id = self.run_id

        # 确定模式
        if self.mode == "auto":
            if self._auto_detected_mode is not None:
                mode = self._auto_detected_mode
            else:
                mode = "processed" if self._auto_has_multiple_mz else "continuous"
        else:
            mode = self.mode

        spec_type = self.spec_type
        mz_compression = self.mz_compression.name
        int_compression = self.intensity_compression.name
        polarity = self.polarity
        scan_direction = self.scan_direction
        scan_pattern = self.scan_pattern
        scan_type = self.scan_type
        line_scan_direction = self.line_scan_direction

        self.xml.write(self.imzml_template.render(locals()))

    @classmethod
    def from_ms_meta(
        cls,
        output_filename: str,
        meta,
        mz_dtype=np.float64,
        intensity_dtype=np.float32,
    ):
        """
        从 MS metadata 创建 ImzMLWriter 实例
        """
        spec_type = "profile" if meta.profile_spectrum is True else "centroid"
        scan_direction = (
            meta.scan_direction if meta.scan_direction is not None else "top_down"
        )
        line_scan_direction = (
            meta.line_scan_direction
            if meta.line_scan_direction is not None
            else "line_left_right"
        )
        scan_pattern = meta.scan_pattern if meta.scan_pattern is not None else "one_way"
        scan_type = meta.scan_type if meta.scan_type is not None else "horizontal_line"

        if bool(getattr(meta, "continuous", None)):
            mode = "continuous"
        elif bool(getattr(meta, "processed", None)):
            mode = "processed"
        else:
            mode = "auto"

        return cls(
            output_filename=output_filename,
            mz_dtype=mz_dtype,  # type: ignore
            intensity_dtype=intensity_dtype,  # type: ignore
            mode=mode,
            spec_type=spec_type,
            scan_direction=scan_direction,
            line_scan_direction=line_scan_direction,
            scan_pattern=scan_pattern,
            scan_type=scan_type,
        )

    def close(self) -> None:
        """Close the writer and finalize files"""
        self.finish()

    def finish(self) -> None:
        """complete writing and close files"""
        if self._finished:
            return
        self._finished = True
        self.ibd.close()
        self._write_xml()
        self.xml.close()

    def __enter__(self) -> "ImzMLWriter":
        return self

    def __exit__(self, exc_t, exc_v, trace) -> None:
        if exc_t is None:
            self.finish()
        else:
            self.ibd.close()
            self.xml.close()
