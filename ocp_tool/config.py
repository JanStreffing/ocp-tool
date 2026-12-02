"""
Configuration module for OCP-Tool.
Handles loading YAML config and provides typed configuration dataclasses.
"""

from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Union
import yaml

from .cycles import AUTO, CycleSpec, resolve_cycle



TRUNCATION_PREFIXES = {
    'cubic-octahedral': 'TCO',
    'linear': 'TL',
    'quadratic': 'TQ',
}


def truncation_prefix(truncation_type: str) -> str:
    """Grid name prefix for a truncation type: TCO, TL or TQ."""
    try:
        return TRUNCATION_PREFIXES[truncation_type]
    except KeyError:
        raise ValueError(f"Unknown truncation type: {truncation_type}")


def gaussian_number(resolution: int, truncation_type: str) -> int:
    """
    Gaussian number N (latitudes between pole and equator) of the grid that
    goes with a spectral truncation.

    linear            N = (T + 1) / 2     reduced grid,    e.g. TL159  -> N80
    quadratic         N = (3T + 1) / 4    full grid,       e.g. TQ21   -> N16
    cubic-octahedral  N = T + 1           octahedral grid, e.g. TCO95  -> O96
    """
    if truncation_type == 'linear':
        return int(resolution / 2 + 0.5)
    if truncation_type == 'quadratic':
        return -(-(3 * resolution + 1) // 4)
    if truncation_type == 'cubic-octahedral':
        return resolution + 1
    raise ValueError(f"Unknown truncation type: {truncation_type}")

@dataclass
class AtmosphereConfig:
    """Atmosphere grid configuration."""
    resolution_list: List[int]
    truncation_type: str  # 'linear', 'quadratic' or 'cubic-octahedral'
    experiment_name: str  # 4-digit ECMWF experiment code
    # OpenIFS cycle of the ICMGG/ICMSH input files: '43r3', '48r1' or 'auto'.
    # See ocp_tool/cycles.py — governs the snow-field layout.
    model_cycle: str = AUTO


@dataclass
class OceanConfig:
    """Ocean grid configuration."""
    grid_name: str
    has_ice_cavities: bool
    mesh_file: Optional[Path]
    intermediate_resolution: str = "r360x181"
    force_overwrite_griddes: bool = False
    # FESOM writes feom itself at runtime, in dist order; ours is mesh order.
    write_oasis_grid: bool = False


@dataclass
class RunoffConfig:
    """Runoff basin modification configuration."""
    manual_basin_removal: List[str]


@dataclass
class LakeConfig:
    """
    Whether to put back the lake fields the land-sea flip destroys.

    Reconciling the OpenIFS mask with the FESOM mesh makes a cell land wherever
    FESOM has no wet node under it, and ``fill_flipped_from_nearest_neighbour``
    then rebuilds its whole surface column from the nearest stable LAND cell.
    Lake cover is only another surface field to that fill, so a cell the input
    called a lake inherits a dry neighbour's ``cl`` and stops being one.

    Measured on TCO95/CORE3 (scripts/analysis/lake_vs_soil_audit.py and
    lake_pipeline_extract.py in the tuning campaign repo), of 319 cells flipped
    from ocean to land: 70 carried ``cl >= 0.5`` in the pristine input --
    the whole Caspian (27/27) and the Great Lakes (17/17) -- and after the flip
    none of them do.

    The option restores the pristine ``cl``, ``dl`` and FLake prognostics at
    every flipped cell. It needs no threshold and no second mode: ``cl`` is the
    lake share of the box and is capped by the water share, so the input file
    has already classified each cell, and restoring its own value gives the
    genuine lakes their ~0.8 and the coastal cells their ~0.02.

    This does NOT change ``lsm``, so all four OASIS masks are unaffected, and it
    does NOT remove those cells from the LPJ-GUESS gridlist, which is built from
    ``lsm`` alone. The soil-type repair is therefore still required and is not
    substitutable by this.
    """
    # Restore pristine cl/dl/FLake prognostics at every flipped cell.
    restore_flipped_lakes: bool = False


@dataclass
class InputPaths:
    """Input directory paths."""
    fesom_mesh: Path
    gaussian_grids_full: Path
    gaussian_grids_reduced: Path  # Selected based on truncation_type
    openifs_default: Path
    runoff_default: Path
    lpj_guess: Path


@dataclass
class OutputPaths:
    """Output directory paths."""
    openifs_modified: Path
    runoff_modified: Path
    oasis: Path
    lpj_guess: Path
    plots: Path


# How step 15 builds the subgrid orography fields. lott_miller is the OpenIFS
# definition (subgrid_oro_lott_miller.py); calnoro is ECHAM's and cannot serve
# OpenIFS; none leaves the input file's fields in place.
SUBGRID_OROGRAPHY_METHODS = ('lott_miller', 'calnoro', 'none')


@dataclass
class PaleoConfig:
    """Paleo reconstruction configuration."""
    enabled: bool
    experiment_id: str  # e.g. "EP", "LP" — used in filenames
    reconstruction_dir: Path  # directory containing reconstruction NetCDF files
    modern_reference_dir: Path  # directory containing modern reference files
    icmsh_input_file: Path  # path to ICMSHaackINIT_CORE2 (spectral topo)
    calnoro_binary: Optional[Path]  # path to compiled calnoro binary
    # Step 15 method: 'lott_miller' (OpenIFS), 'calnoro' (ECHAM) or 'none'
    subgrid_orography: str = 'lott_miller'
    # 1' DEM the Lott and Miller statistics are computed from (ETOPO1 Ice)
    fine_orography: Optional[Path] = None
    # Reconstruction file names (relative to reconstruction_dir)
    ice_mask_file: str = "{exp_id}_icemask_v1.0.nc"
    topography_file: str = "{exp_id}_topo_v1.0.nc"
    lsm_file: str = "{exp_id}_LSM_v1.0.nc"
    lake_file: str = "{exp_id}_lake_v1.0.nc"
    soil_file: str = "{exp_id}_soil_v1.0.nc"
    biome_file: str = "{exp_id}_mbiome_v1.0.nc"
    # Modern reference file names (relative to modern_reference_dir)
    modern_topo_file: str = "Modern_std_topo_v1.0.nc"
    modern_lake_file: str = "Modern_std_soil_lake_v1.0.nc"

    def get_reconstruction_file(self, file_attr: str) -> Path:
        """Get full path to a reconstruction file, substituting experiment_id."""
        template = getattr(self, file_attr)
        filename = template.format(exp_id=self.experiment_id)
        return self.reconstruction_dir / filename

    def get_modern_file(self, file_attr: str) -> Path:
        """Get full path to a modern reference file."""
        filename = getattr(self, file_attr)
        return self.modern_reference_dir / filename


@dataclass
class ProcessingOptions:
    """Processing options."""
    verbose: bool
    parallel_workers: int
    use_dask: bool
    generate_rmp: bool = True  # Generate OASIS remapping weight files
    # Appended to the modified ICMGG and to the LPJ-GUESS slt file. Files written
    # before ocp-tool 863c94a gave every flipped cell soil type 6 and left the rest
    # of its ocean column in place, and experiments already running use them under
    # their unsuffixed names. Writing a new suffix by default keeps those readable.
    output_suffix: str = '_v2'


@dataclass
class IceRegionConfig:
    """One ice-sheet domain coupled through OASIS."""
    name: str          # 4-character OASIS grid name, e.g. 'ismp'
    grid_file: Path    # PISM file with x/y/lat/lon/mapping
    prefix: str = ""   # ISM-mapper region prefix for field names, e.g. 'antar'


@dataclass
class IceConfig:
    """Ice-sheet coupling. Off unless ice.enabled is true."""
    enabled: bool
    regions: List[IceRegionConfig]


@dataclass
class OCPConfig:
    """Main configuration container."""
    atmosphere: AtmosphereConfig
    ocean: OceanConfig
    runoff: RunoffConfig
    input_paths: InputPaths
    output_paths: OutputPaths
    options: ProcessingOptions
    root_dir: Path
    lakes: LakeConfig = field(default_factory=LakeConfig)
    paleo: Optional[PaleoConfig] = None
    ice: Optional[IceConfig] = None
    
    @property
    def co2_grib_file(self) -> Path:
        return self.input_paths.openifs_default / 'cams_co2_initial.grib'
    
    @property
    def co2_emissions_grib_file(self) -> Path:
        return self.input_paths.openifs_default / 'cams_co2_emissions.grib'
    
    @property
    def albedo_file(self) -> Path:
        return self.input_paths.openifs_default / 'bare_soil_albedos.grb'
    
    @property
    def cycle(self) -> CycleSpec:
        """
        OpenIFS cycle of the input files, resolved once and cached.

        Either taken from ``atmosphere.model_cycle`` or auto-detected from the
        input ICMGG file. An explicit setting that contradicts the file raises.
        """
        cached = getattr(self, '_cycle_spec', None)
        if cached is None:
            cached = resolve_cycle(
                self.atmosphere.model_cycle,
                self.get_icmgg_input_file(),
                verbose=self.options.verbose,
            )
            self._cycle_spec = cached
        return cached

    def get_icmgg_input_file(self) -> Path:
        """Get path to input ICMGG file."""
        return self.input_paths.openifs_default / f'ICMGG{self.atmosphere.experiment_name}INIT'

    def get_icmgg_output_file(self) -> Path:
        """Get path to output ICMGG INIT file."""
        return (self.output_paths.openifs_modified /
                f'ICMGG{self.atmosphere.experiment_name}INIT_{self.ocean.grid_name}'
                f'{self.options.output_suffix}')
    
    def get_icmgg_iniua_input_file(self) -> Path:
        """Get path to input ICMGG INIUA file."""
        return self.input_paths.openifs_default / f'ICMGG{self.atmosphere.experiment_name}INIUA'

    def get_icmgg_iniua_file(self) -> Path:
        """Get path to output ICMGG INIUA file."""
        return self.output_paths.openifs_modified / f'ICMGG{self.atmosphere.experiment_name}INIUA'
    
    def get_icmcl_input_file(self) -> Path:
        """Get path to input ICMCL file (monthly climatologies)."""
        return self.input_paths.openifs_default / f'ICMCL{self.atmosphere.experiment_name}INIT'

    def get_icmcl_output_file(self) -> Path:
        """Get path to output ICMCL file."""
        suffix = f'_{self.paleo.experiment_id}' if self.paleo else f'_{self.ocean.grid_name}'
        return self.output_paths.openifs_modified / f'ICMCL{self.atmosphere.experiment_name}INIT{suffix}'

    def get_icmsh_input_file(self) -> Path:
        """Get path to input ICMSH file (spectral topography)."""
        if self.paleo and self.paleo.icmsh_input_file:
            return self.paleo.icmsh_input_file
        return self.input_paths.openifs_default / f'ICMSH{self.atmosphere.experiment_name}INIT'
    
    def get_icmsh_output_file(self) -> Path:
        """Get path to output ICMSH file."""
        suffix = f'_{self.paleo.experiment_id}' if self.paleo else f'_{self.ocean.grid_name}'
        return self.output_paths.openifs_modified / f'ICMSH{self.atmosphere.experiment_name}INIT{suffix}'


def load_config(config_path: Union[str, Path]) -> OCPConfig:
    """
    Load configuration from YAML file.
    
    Args:
        config_path: Path to config.yaml file
        
    Returns:
        OCPConfig dataclass with all configuration
    """
    config_path = Path(config_path).resolve()
    
    with open(config_path, 'r') as f:
        raw = yaml.safe_load(f)
    
    # Auto-detect root_dir: use config file's parent's parent (configs/ -> root)
    # or explicit path if provided
    if 'root_dir' in raw.get('paths', {}) and raw['paths']['root_dir']:
        root_dir = Path(raw['paths']['root_dir'])
    else:
        # Assume config is in <root>/configs/
        root_dir = config_path.parent.parent
    
    # Determine reduced grid path based on truncation type
    truncation_type = raw['atmosphere']['truncation_type']
    if truncation_type == 'cubic-octahedral':
        reduced_grid_key = 'gaussian_grids_octahedral_reduced'
    elif truncation_type == 'linear':
        reduced_grid_key = 'gaussian_grids_linear_reduced'
    elif truncation_type == 'quadratic':
        # Full (regular) Gaussian grid: there is no reduced grid file, the
        # grid is computed and cached next to the full-grid descriptions
        reduced_grid_key = 'gaussian_grids_full'
    else:
        raise ValueError(f"Unknown truncation type: {truncation_type}")
    
    # Build paths - resolve relative paths against root_dir
    def resolve_path(path_str: str) -> Path:
        p = Path(path_str)
        if p.is_absolute():
            return p
        return root_dir / p
    
    input_paths = InputPaths(
        fesom_mesh=resolve_path(raw['paths']['input']['fesom_mesh']),
        gaussian_grids_full=resolve_path(raw['paths']['input']['gaussian_grids_full']),
        gaussian_grids_reduced=resolve_path(raw['paths']['input'][reduced_grid_key]),
        openifs_default=resolve_path(raw['paths']['input']['openifs_default']),
        runoff_default=resolve_path(raw['paths']['input']['runoff_default']),
        lpj_guess=resolve_path(raw['paths']['input']['lpj_guess']),
    )
    
    # Auto-compute output directory name from atmosphere and ocean settings
    # Format: TCO{resolution}_{ocean_grid} (e.g., TCO95_CORE2, TCO319_CORE3)
    resolution = raw['atmosphere']['resolution_list'][0]  # Use first resolution
    ocean_grid = raw['ocean']['grid_name']
    trunc_prefix = truncation_prefix(truncation_type)
    output_subdir = f"{trunc_prefix}{resolution}_{ocean_grid}"
    
    output_base = root_dir / "output" / output_subdir
    output_paths = OutputPaths(
        openifs_modified=output_base / "openifs_input_modified",
        runoff_modified=output_base / "runoff_map_modified",
        oasis=output_base / "oasis_mct3_input",
        lpj_guess=output_base / "lpj-guess",
        plots=output_base / "plots",
    )
    
    return OCPConfig(
        atmosphere=AtmosphereConfig(
            resolution_list=raw['atmosphere']['resolution_list'],
            truncation_type=truncation_type,
            experiment_name=raw['atmosphere']['experiment_name'],
            model_cycle=raw['atmosphere'].get('model_cycle', AUTO),
        ),
        ocean=OceanConfig(
            grid_name=raw['ocean']['grid_name'],
            has_ice_cavities=raw['ocean']['has_ice_cavities'],
            mesh_file=Path(raw['ocean']['mesh_file']) if raw['ocean']['mesh_file'] is not None else None,
            intermediate_resolution=raw['ocean'].get('intermediate_resolution', 'r360x181'),
            force_overwrite_griddes=raw['ocean'].get('force_overwrite_griddes', False),
            write_oasis_grid=raw['ocean'].get('write_oasis_grid', False),
        ),
        runoff=RunoffConfig(
            manual_basin_removal=raw['runoff']['manual_basin_removal'],
        ),
        lakes=LakeConfig(
            restore_flipped_lakes=raw.get('lakes', {}).get(
                'restore_flipped_lakes', False),
        ),
        input_paths=input_paths,
        output_paths=output_paths,
        options=ProcessingOptions(
            verbose=raw['options']['verbose'],
            parallel_workers=raw['options']['parallel_workers'],
            use_dask=raw['options']['use_dask'],
            generate_rmp=raw['options'].get('generate_rmp', True),
            output_suffix=raw['options'].get('output_suffix', '_v2'),
        ),
        root_dir=root_dir,
        paleo=_load_paleo_config(raw, resolve_path) if 'paleo' in raw else None,
        ice=_load_ice_config(raw, resolve_path) if 'ice' in raw else None,
    )


def _load_ice_config(raw: dict, resolve_path) -> Optional[IceConfig]:
    """Parse the ice section from raw YAML config. Off by default."""
    ice_raw = raw.get('ice', {})
    if not ice_raw.get('enabled', False):
        return None

    regions = []
    for region in ice_raw.get('regions', []):
        name = region['name']
        if len(name) != 4:
            raise ValueError(
                f"ice.regions: OASIS grid name must be 4 characters, got {name!r}"
            )
        regions.append(IceRegionConfig(
            name=name,
            grid_file=resolve_path(region['grid_file']),
            prefix=region.get('prefix', name),
        ))
    if not regions:
        raise ValueError("ice.enabled is true but no ice.regions were given")
    return IceConfig(enabled=True, regions=regions)


def _load_paleo_config(raw: dict, resolve_path) -> Optional[PaleoConfig]:
    """Parse paleo section from raw YAML config."""
    paleo_raw = raw.get('paleo', {})
    if not paleo_raw.get('enabled', False):
        return None

    calnoro_binary = (resolve_path(paleo_raw['calnoro_binary'])
                      if paleo_raw.get('calnoro_binary') else None)
    fine_orography = (resolve_path(paleo_raw['fine_orography'])
                      if paleo_raw.get('fine_orography') else None)
    # A config that names only a calnoro binary predates the method switch and
    # meant calnoro; keep it working.
    method = paleo_raw.get('subgrid_orography')
    if method is None:
        method = 'calnoro' if calnoro_binary else 'lott_miller'
    method = str(method).lower()
    if method not in SUBGRID_OROGRAPHY_METHODS:
        raise ValueError(
            f"paleo.subgrid_orography must be one of "
            f"{', '.join(SUBGRID_OROGRAPHY_METHODS)}, got {method!r}"
        )
    if method == 'lott_miller' and fine_orography is None:
        raise ValueError(
            "paleo.subgrid_orography is 'lott_miller' (the default for paleo "
            "runs) but paleo.fine_orography is not set. Point it at a 1 arc-minute "
            "DEM, the ETOPO1 Ice surface grid (ETOPO1_Ice_c_gmt4.grd), or set "
            "paleo.subgrid_orography: none to keep the input file's fields."
        )
    if method == 'calnoro' and calnoro_binary is None:
        raise ValueError(
            "paleo.subgrid_orography is 'calnoro' but paleo.calnoro_binary is not set"
        )

    return PaleoConfig(
        enabled=True,
        experiment_id=paleo_raw['experiment_id'],
        reconstruction_dir=resolve_path(paleo_raw['reconstruction_dir']),
        modern_reference_dir=resolve_path(paleo_raw['modern_reference_dir']),
        icmsh_input_file=resolve_path(paleo_raw['icmsh_input_file']),
        calnoro_binary=calnoro_binary,
        subgrid_orography=method,
        fine_orography=fine_orography,
        ice_mask_file=paleo_raw.get('ice_mask_file', '{exp_id}_icemask_v1.0.nc'),
        topography_file=paleo_raw.get('topography_file', '{exp_id}_topo_v1.0.nc'),
        lsm_file=paleo_raw.get('lsm_file', '{exp_id}_LSM_v1.0.nc'),
        lake_file=paleo_raw.get('lake_file', '{exp_id}_lake_v1.0.nc'),
        soil_file=paleo_raw.get('soil_file', '{exp_id}_soil_v1.0.nc'),
        biome_file=paleo_raw.get('biome_file', '{exp_id}_mbiome_v1.0.nc'),
        modern_topo_file=paleo_raw.get('modern_topo_file', 'Modern_std_topo_v1.0.nc'),
        modern_lake_file=paleo_raw.get('modern_lake_file', 'Modern_std_soil_lake_v1.0.nc'),
    )


# Constants
EARTH_RADIUS_M = 6371.0 * 1e3  # Earth radius in meters
