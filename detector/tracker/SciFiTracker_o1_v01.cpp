/* This is a DD4hep detector description for the SciFi tracker of ALLEGRO, based on the standalone SciFiMatG4 application (https://gitlab.cern.ch/lphe-lab-tools/SciFiMatG4)
The relevant xml files are SciFi_materials.xml and SciFi_tracker.xml, which are included in the main ALLEGRO_o2_v01.xml file
Authors: E. De Santis, Ismet Siral
Based on the DD4Hep implementation of the SciFi tracker at LHCb (https://gitlab.cern.ch/lhcb/Detector/-/blob/master/Detector/FT/src/FT_geo.cpp) and on the k4hep implementation of the ARC detector for CLD (also contained in the k4hep project) for the optical physics
*/




//#include "Core/UpgradeTags.h"
#include "DD4hep/DetFactoryHelper.h"
#include "DD4hep/Printout.h"
#include "DD4hep/detail/DetectorInterna.h"
#include "TClass.h"
#include "XML/Utilities.h"
#include "DD4hep/OpticalSurfaces.h"
#include <cmath>
#include "Math/AxisAngle.h"
#include "Math/GenVector/DisplacementVector3D.h"
#include "detectorCommon/SciFiFiberMap.h"


using namespace std;

#define HELPER_CLASS_DEFAULTS( x )                                                                                     \
  x()                      = default;                                                                                  \
  x( x&& )                 = default;                                                                                  \
  x( const x& )            = default;                                                                                  \
  x& operator=( const x& ) = default;                                                                                  \
  ~x()                     = default

namespace {

  /// Helper class to build the SciFi tracker geometry
  struct SciFiBuild : public dd4hep::xml::tools::VolumeBuilder {
    bool m_build_layers   = false;
    bool m_build_stations = false;

    // ── Shared fiber parameters (from XML constants) ──
    double fiber_radius  = 0.0;
    double core_frac     = 0.0;
    double clad1_frac    = 0.0;
    double clad2_frac    = 0.0;
    double fiber_length  = 0.0;
    int    n_layers      = 0;
    double mat_width     = 0.0; // global default matWidth (from DectDimensions.xml)

    // ── Shared SiPM parameters ──
    double strip_width          = 0.0;
    double strip_height         = 0.0;
    double strip_thickness      = 0.0;
    double pixel_thickness      = 0.0;
    double air_gap_sensitive    = 0.0;
    int    npixel_strip_width   = 0;
    int    npixel_strip_height  = 0;
    double pixel_sensitive_ratio = 0.0;
    const bool   simple_sipm           = true;

    // ── Per-layer barrel config (mirrors G4 BarrelLayerConfig) ──
    struct BarrelLayerConfig {
      double radius, mat_width;
      int    twist_segments, direction, n_sides;
      double internal_angle, total_twist, actual_radius, in_radius;
      double helix_angle;
    };
    std::vector<BarrelLayerConfig> m_barrel_layers;

    // ── Endcap layer config ──
    struct EndCapLayerConfig {
      double z_position, endcap_half, mat_half_width, beam_hole_half;
      int    n_mats, layer_index;
      bool   fiber_along_x;
    };
    std::vector<EndCapLayerConfig> m_endcap_layers;

    // ── Debug layer config: arbitrary placement, choice of build method ──
    struct DebugLayerConfig {
      double x, y, z;
      double rot_x, rot_y, rot_z;
      double mat_width, twist_angle;
      bool   use_legacy;
    };
    std::vector<DebugLayerConfig> m_debug_layers;

    // ── Shared fiber volumes and surfaces (initialized once) ──
    dd4hep::Volume         m_coreVol, m_clad1Vol, m_clad2Vol;
    bool                   m_fiberVolsInit = false;

    struct Module {
      double      sign = 1.0, leftHoleSizeY = 0, rightHoleSizeY = 0;
      std::string left, right;
      Module( double sgn, double hl, double hr, const std::string& l, const std::string& r )
          : sign( sgn ), leftHoleSizeY( hl ), rightHoleSizeY( hr ), left( l ), right( r ) {}
      HELPER_CLASS_DEFAULTS( Module );
    };
    std::map<std::string, Module> m_modules;
    std::map<std::string, double> HoleType;

    // Fiber maps — one per distinct mat type
    std::vector<SciFi::FiberMap> m_fiberMaps;
    std::map<int, int> m_nfibx_to_mapIdx;
    int m_lastMapIdx = -1;
    std::map<int, int> m_layerToMapIdx;

    /// Initializing constructor
    SciFiBuild( dd4hep::Detector& description, xml_elt_t e, dd4hep::SensitiveDetector sens );
    SciFiBuild()                              = delete;
    SciFiBuild( SciFiBuild&& )                 = delete;
    SciFiBuild( const SciFiBuild& )            = delete;
    SciFiBuild& operator=( const SciFiBuild& ) = delete;
    virtual ~SciFiBuild();

    void init_fiber_volumes();
    void place_fiber( dd4hep::Volume motherVol, dd4hep::Transform3D tr );
    void build_fiber( dd4hep::Volume motherVol, double x0, double y0,
                      double twistAngle, double halfLen );
    dd4hep::Volume build_sipm();
    dd4hep::Assembly build_mat( double twistAngle, double layerMatWidth,
                                double bendAngle = 0.0, int direction = 1,
                                double fiberLen = -1.0 );
    dd4hep::Assembly build_mat_legacy( double layerMatWidth );
    void build_barrel_layer( dd4hep::Volume motherVol, const BarrelLayerConfig& cfg, int layerIdx );
    void build_endcap_layer( dd4hep::Volume motherVol, const EndCapLayerConfig& cfg );
    void build_debug_layer( dd4hep::Volume motherVol, const DebugLayerConfig& cfg );
    void build_detector();
  };

  /// Initializing constructor
  SciFiBuild::SciFiBuild( dd4hep::Detector& dsc, xml_elt_t e, dd4hep::SensitiveDetector sens )
      : dd4hep::xml::tools::VolumeBuilder( dsc, e, sens ) {
    xml_comp_t x_dbg = x_det.child( _U( debug ), false );
    if ( x_dbg ) {
      for ( xml_coll_t i( x_dbg, _U( item ) ); i; ++i ) {
        xml_comp_t  c( i );
        std::string n = c.nameStr();
        if ( n == "build_layers" ) m_build_layers = c.attr<bool>( _U( value ) );
        if ( n == "build_stations" ) m_build_stations = c.attr<bool>( _U( value ) );
      }
    }

    // ── Shared parameters from XML constants ──
    fiber_radius        = dd4hep::_toDouble( "SciFi:fibreRadius" );
    core_frac           = dd4hep::_toDouble( "SciFi:coreFraction" );
    clad1_frac          = dd4hep::_toDouble( "SciFi:clad1Fraction" );
    clad2_frac          = dd4hep::_toDouble( "SciFi:clad2Fraction" );
    mat_width           = dd4hep::_toDouble( "SciFi:matWidth" );
    fiber_length        = dd4hep::_toDouble( "SciFi:fibreLength" );
    n_layers            = dd4hep::_toInt( "SciFi:nLayers" );
    strip_width         = dd4hep::_toDouble( "SciFi:stripWidth" );
    strip_height        = dd4hep::_toDouble( "SciFi:stripHeight" );
    strip_thickness     = dd4hep::_toDouble( "SciFi:stripThickness" );
    pixel_thickness     = dd4hep::_toDouble( "SciFi:pixelThickness" );
    air_gap_sensitive   = dd4hep::_toDouble( "SciFi:airGapSensitive" );
    npixel_strip_width  = dd4hep::_toInt( "SciFi:npixelPerStripWidth" );
    npixel_strip_height = dd4hep::_toInt( "SciFi:npixelPerStripHeight" );
    pixel_sensitive_ratio = dd4hep::_toDouble( "SciFi:pixelSensitiveRatio" );

    // ── Parse <layer_barrel> children — each is one concentric barrel layer ──
    for ( xml_coll_t li( x_det, _Unicode( layer_barrel ) ); li; ++li ) {
      xml_comp_t x_layer = li;
      BarrelLayerConfig cfg;
      cfg.radius         = x_layer.attr<double>( _Unicode( radius ) );
      cfg.mat_width      = x_layer.hasAttr( _Unicode( matWidth ) )
                               ? x_layer.attr<double>( _Unicode( matWidth ) ) : mat_width;
      cfg.twist_segments = x_layer.attr<int>( _Unicode( twistSegments ) );
      cfg.direction      = x_layer.attr<int>( _Unicode( direction ) );

      double half_w      = cfg.mat_width / 2.0;
      cfg.n_sides        = (int)std::round( M_PI / std::asin( half_w / cfg.radius ) );
      cfg.internal_angle = 2.0 * M_PI / cfg.n_sides;
      cfg.total_twist    = cfg.internal_angle * cfg.twist_segments;
      cfg.actual_radius  = half_w / std::sin( M_PI / cfg.n_sides );
      cfg.in_radius      = cfg.actual_radius * std::cos( M_PI / cfg.n_sides );
      cfg.helix_angle    = std::atan( cfg.actual_radius * cfg.total_twist / fiber_length );

      dd4hep::printout( dd4hep::INFO, "SciFi-geo",
          "+++ Barrel layer %d: R=%.1f mm  nSides=%d  twist=%.2f deg  helix=%.2f deg  dir=%+d  matW=%.1f mm",
          (int)m_barrel_layers.size(), cfg.radius / dd4hep::mm, cfg.n_sides,
          cfg.total_twist * 180.0 / M_PI, cfg.helix_angle * 180.0 / M_PI,
          cfg.direction, cfg.mat_width / dd4hep::mm );

      m_barrel_layers.push_back( cfg );
    }

    // ── Parse <layer_endcap> children — endcap disk layers ──
    int ecIdx = 0;
    for ( xml_coll_t li( x_det, _Unicode( layer_endcap ) ); li; ++li ) {
      xml_comp_t x_layer = li;
      EndCapLayerConfig cfg;
      cfg.z_position    = x_layer.attr<double>( _Unicode( zPosition ) );
      double endcap_side = x_layer.hasAttr( _Unicode( endCapSide ) )
                               ? x_layer.attr<double>( _Unicode( endCapSide ) ) : 4050.0 * dd4hep::mm;
      double mw          = x_layer.hasAttr( _Unicode( matWidth ) )
                               ? x_layer.attr<double>( _Unicode( matWidth ) ) : mat_width;
      double beam_hole   = x_layer.hasAttr( _Unicode( beamHole ) )
                               ? x_layer.attr<double>( _Unicode( beamHole ) ) : 200.0 * dd4hep::mm;
      std::string dir_s  = x_layer.hasAttr( _Unicode( direction ) )
                               ? x_layer.attr<std::string>( _Unicode( direction ) ) : "x";

      cfg.endcap_half    = endcap_side / 2.0;
      cfg.mat_half_width = mw / 2.0;
      cfg.beam_hole_half = beam_hole / 2.0;
      cfg.n_mats         = (int)std::ceil( endcap_side / mw );
      cfg.fiber_along_x  = ( dir_s == "x" || dir_s == "X" );
      cfg.layer_index    = (int)m_barrel_layers.size() + ecIdx;

      dd4hep::printout( dd4hep::INFO, "SciFi-geo",
          "+++ Endcap layer %d: z=%.1f mm  side=%.1f mm  beamHole=%.1f mm  nMats=%d  fiber=%s  matW=%.1f mm",
          ecIdx, cfg.z_position / dd4hep::mm, endcap_side / dd4hep::mm,
          beam_hole / dd4hep::mm, cfg.n_mats, dir_s.c_str(), mw / dd4hep::mm );

      m_endcap_layers.push_back( cfg );
      ++ecIdx;
    }

    // ── Parse <layer_debug> children — arbitrary single-mat placement for testing ──
    for ( xml_coll_t li( x_det, _Unicode( layer_debug ) ); li; ++li ) {
      xml_comp_t x_layer = li;
      DebugLayerConfig cfg;
      cfg.x           = x_layer.attr<double>( _Unicode( x ) );
      cfg.y           = x_layer.attr<double>( _Unicode( y ) );
      cfg.z           = x_layer.attr<double>( _Unicode( z ) );
      cfg.rot_x       = x_layer.hasAttr( _Unicode( rotX ) )
                            ? x_layer.attr<double>( _Unicode( rotX ) ) : 0.0;
      cfg.rot_y       = x_layer.hasAttr( _Unicode( rotY ) )
                            ? x_layer.attr<double>( _Unicode( rotY ) ) : 0.0;
      cfg.rot_z       = x_layer.hasAttr( _Unicode( rotZ ) )
                            ? x_layer.attr<double>( _Unicode( rotZ ) ) : 0.0;
      cfg.mat_width   = x_layer.hasAttr( _Unicode( matWidth ) )
                            ? x_layer.attr<double>( _Unicode( matWidth ) ) : mat_width;
      cfg.twist_angle = x_layer.hasAttr( _Unicode( twistAngle ) )
                            ? x_layer.attr<double>( _Unicode( twistAngle ) ) : 0.0;
      cfg.use_legacy  = x_layer.hasAttr( _Unicode( useLegacy ) )
                            ? x_layer.attr<bool>( _Unicode( useLegacy ) ) : false;

      dd4hep::printout( dd4hep::INFO, "SciFi-geo",
          "+++ Debug layer: pos=(%.1f, %.1f, %.1f) mm  rot=(%.1f, %.1f, %.1f) deg  twist=%.2f deg  legacy=%s",
          cfg.x / dd4hep::mm, cfg.y / dd4hep::mm, cfg.z / dd4hep::mm,
          cfg.rot_x * 180.0 / M_PI, cfg.rot_y * 180.0 / M_PI, cfg.rot_z * 180.0 / M_PI,
          cfg.twist_angle * 180.0 / M_PI, cfg.use_legacy ? "yes" : "no" );

      m_debug_layers.push_back( cfg );
    }
  }

  SciFiBuild::~SciFiBuild() {}

  // ── Fiber volume initialization (shared by straight and twisted placement) ──

  void SciFiBuild::init_fiber_volumes() {
    if ( m_fiberVolsInit ) return;
    m_fiberVolsInit = true;

    dd4hep::Material fibre_core  = description.material( "ScintCoreMaterial" );
    dd4hep::Material fibre_clad1 = description.material( "InnerCladdingMaterial" );
    dd4hep::Material fibre_clad2 = description.material( "OuterCladdingMaterial" );

    double half_len = fiber_length / 2.0;
    double core_r   = fiber_radius * core_frac;
    double clad1_r  = fiber_radius * clad1_frac;
    double clad2_r  = fiber_radius * clad2_frac;

    dd4hep::Tube coreSolid( 0.0, core_r, half_len );
    dd4hep::Tube clad1Solid( core_r, clad1_r, half_len );
    dd4hep::Tube clad2Solid( clad1_r, clad2_r, half_len );

    m_coreVol  = dd4hep::Volume( "lvSciFiFiberCore", coreSolid, fibre_core );
    m_clad1Vol = dd4hep::Volume( "lvSciFiFiberClad1", clad1Solid, fibre_clad1 );
    m_clad2Vol = dd4hep::Volume( "lvSciFiFiberClad2", clad2Solid, fibre_clad2 );

    m_coreVol.setVisAttributes( description, "SciFi:FiberCoreVis" );
    m_clad1Vol.setVisAttributes( description, "SciFi:FiberClad1Vis" );
    m_clad2Vol.setVisAttributes( description, "SciFi:FiberClad2Vis" );

    dd4hep::OpticalSurfaceManager surfMgr = description.surfaceManager();
    dd4hep::OpticalSurface coreCladSurf = surfMgr.opticalSurface( "Core_InnerClad_Surface" );
    dd4hep::OpticalSurface cladCladSurf = surfMgr.opticalSurface( "InnerClad_OuterClad_Surface" );
    dd4hep::OpticalSurface outerSurf    = surfMgr.opticalSurface( "OuterClad_Surface" );

    dd4hep::SkinSurface( description, detector, "core_skin",  coreCladSurf, m_coreVol );
    dd4hep::SkinSurface( description, detector, "clad1_skin", cladCladSurf, m_clad1Vol );
    dd4hep::SkinSurface( description, detector, "clad2_skin", outerSurf,    m_clad2Vol );

    dd4hep::printout( dd4hep::DEBUG, "SciFi-geo",
        "+++ Built (once) fiber cross-section: core r=%.4f clad1 r=%.4f clad2 r=%.4f (mm)",
        core_r, clad1_r, clad2_r );
  }

  // ── Place one fiber (3 volumes) at given transform ──
  // Optical surfaces are SkinSurfaces set once in init_fiber_volumes.

  void SciFiBuild::place_fiber( dd4hep::Volume motherVol, dd4hep::Transform3D tr ) {
    init_fiber_volumes();
    motherVol.placeVolume( m_coreVol, tr );
    motherVol.placeVolume( m_clad1Vol, tr );
    motherVol.placeVolume( m_clad2Vol, tr );
  }

  // ── Place one fiber at grid position (x0,y0), with optional twist ──
  // Mirrors G4 ConstructFiber: always a straight G4Tubs, only the placement changes.
  // twistAngle = 0 → fiber at (x0, y0, 0) along z (straight mat)
  // twistAngle ≠ 0 → start/end rotated by ∓φ/2, fiber tilted to span between twisted faces

  void SciFiBuild::build_fiber( dd4hep::Volume motherVol, double x0, double y0,
                                 double twistAngle, double halfLen ) {
    double phi_half = twistAngle / 2.0;
    double c = std::cos( phi_half );
    double s = std::sin( phi_half );

    // Start point (z = -halfLen), grid rotated by -φ/2
    double x_start = x0 * c + y0 * s;
    double y_start = -x0 * s + y0 * c;
    // End point (z = +halfLen), grid rotated by +φ/2
    double x_end = x0 * c - y0 * s;
    double y_end = x0 * s + y0 * c;

    double dx = x_end - x_start;
    double dy = y_end - y_start;
    double dz = 2.0 * halfLen;

    double cx = ( x_start + x_end ) / 2.0;
    double cy = ( y_start + y_end ) / 2.0;

    dd4hep::Transform3D tr;
    if ( std::abs( dx ) < 1e-12 && std::abs( dy ) < 1e-12 ) {
      tr = dd4hep::Transform3D( dd4hep::RotationZYX(), dd4hep::Position( cx, cy, 0.0 ) );
    } else {
      double dirMag = std::sqrt( dx * dx + dy * dy + dz * dz );
      double angle = std::acos( std::min( dz / dirMag, 1.0 ) );
      double ax = -dy, ay = dx;
      double aMag = std::sqrt( ax * ax + ay * ay );
      ROOT::Math::AxisAngle rot( ROOT::Math::XYZVector( ax / aMag, ay / aMag, 0.0 ), angle );
      tr = dd4hep::Transform3D( rot, dd4hep::Position( cx, cy, 0.0 ) );
    }
    place_fiber( motherVol, tr );
  }

  // ── SiPM array ──
  // simpleSiPM=true  → single sensitive slab (hit position recorded, pixel mapping offline)
  // simpleSiPM=false → full pixel geometry with dead-area optical surface

  dd4hep::Volume SciFiBuild::build_sipm() {
    static dd4hep::Volume sipmVol;

    if ( !sipmVol.isValid()) {

      int n_strips_x     = (int)std::floor( mat_width / strip_width );
      double sipm_width  = strip_width * n_strips_x;
      double sipm_half_z = ( pixel_thickness + strip_thickness + air_gap_sensitive ) / 2.0;

      if ( simple_sipm ) {
        // ── Simple mode: single sensitive slab ──
        dd4hep::Box sipmSolid( sipm_width/2.0, strip_height/2.0, sipm_half_z );
        sipmVol = dd4hep::Volume( "lvSciFiSiPMArray", sipmSolid, description.material("SciFiEpoxy") );
        sipmVol.setVisAttributes( description, "SciFi:SiPMVis" );
        sipmVol.setSensitiveDetector( sensitive );
	dd4hep::printout( dd4hep::INFO, "SciFi-geo","Simple SiPM");
      } else {
        // ── Full pixel mode ──
	dd4hep::printout( dd4hep::INFO, "SciFi-geo","Old SiPM");
        dd4hep::Box sipmSolid( sipm_width/2.0, (strip_height*1.2)/2.0, sipm_half_z );
        sipmVol = dd4hep::Volume( "lvSciFiSiPMArray", sipmSolid, description.material("SciFiAirGap") );
        sipmVol.setVisAttributes( description, "SciFi:SiPMVis" );

        dd4hep::Box    stripSolid( strip_width/2.0, strip_height/2.0, strip_thickness/2.0 );
        dd4hep::Volume stripVol( "lvSciFiSiPMStrip", stripSolid, description.material("SciFiEpoxy") );
        stripVol.setVisAttributes( description.invisible() );

        double pixel_dim_x = strip_width  / npixel_strip_width;
        double pixel_dim_y = strip_height / npixel_strip_height;
        dd4hep::Box pixelBase( pixel_dim_x/2.0, pixel_dim_y/2.0, pixel_thickness/2.0 );
        dd4hep::Box sensitiveBase( pixel_dim_x*std::sqrt(pixel_sensitive_ratio)/2.0,
                                  pixel_dim_y*std::sqrt(pixel_sensitive_ratio)/2.0, pixel_thickness/2.0 );
        dd4hep::SubtractionSolid pixelSolid( pixelBase, sensitiveBase );

        dd4hep::Volume pixelVol( "lvSciFiPixel", pixelSolid, description.material("SciFiEpoxy") );
        pixelVol.setVisAttributes( description.invisible() );

        dd4hep::OpticalSurfaceManager deadSurfMgr = description.surfaceManager();
        dd4hep::OpticalSurface deadPixelSurf      = deadSurfMgr.opticalSurface("DeadPixel_Surface");
        dd4hep::SkinSurface(description, detector, "dead_pixel_surface", deadPixelSurf, pixelVol);

        dd4hep::Volume sensitiveVol( "lvSciFiPixelSensitive", sensitiveBase, description.material("SciFiEpoxy") );
        sensitiveVol.setVisAttributes( description.invisible() );
        sensitiveVol.setSensitiveDetector( sensitive );

        double y_dist_sipm = ( (0.210/0.250) * 2.0 * fiber_radius ) / 2.0;
        double y_strip    = y_dist_sipm * ( n_layers / 2.0 ) - fiber_radius / 2.0 - y_dist_sipm * (double)( n_layers / 2 );
        double y_pix_base = y_dist_sipm * ( n_layers / 2.0 ) - fiber_radius + pixel_dim_y - y_dist_sipm * (double)( n_layers / 2 );

        double pz = -sipm_half_z + strip_thickness + pixel_thickness/2.0 + air_gap_sensitive;

        dd4hep::Box    stripContainerSolid( strip_width/2.0, (strip_height*1.2)/2.0, pixel_thickness/2.0 );
        dd4hep::Volume stripContainer( "lvSciFiStripContainer", stripContainerSolid, description.material("SciFiAirGap") );
        stripContainer.setVisAttributes( description.invisible() );

        for ( int i = 0; i < npixel_strip_width; ++i ) {
          for ( int j = 0; j < npixel_strip_height; ++j ) {
            double px = -strip_width/2.0 + pixel_dim_x/2.0 + i*pixel_dim_x;
            double py = y_pix_base - strip_height/2.0 + pixel_dim_y/2.0 + j*pixel_dim_y;
            dd4hep::Position pixPos( px, py, 0.0 );
            stripContainer.placeVolume( pixelVol, pixPos );
            int sipm_copy_no = i + npixel_strip_width*j;
            dd4hep::PlacedVolume pixelsensitiveareaPV = stripContainer.placeVolume( sensitiveVol, sipm_copy_no, pixPos );
            pixelsensitiveareaPV.addPhysVolID( "pixelX", i );
            pixelsensitiveareaPV.addPhysVolID( "pixelY", j );
          }
        }

        double x_offset = strip_width * (n_strips_x - 1) / 2.0;
        for ( int k = 0; k < n_strips_x; ++k ) {
          double x_strip = strip_width*k - x_offset;
          dd4hep::Position stripPos( x_strip, y_strip, strip_thickness/2.0 + air_gap_sensitive - sipm_half_z );
          sipmVol.placeVolume( stripVol, stripPos );

          dd4hep::Position stripContainerPos( x_strip, 0.0, pz );
          dd4hep::PlacedVolume stripContainerPV = sipmVol.placeVolume( stripContainer, stripContainerPos );
          stripContainerPV.addPhysVolID( "strip", k );
        }
      }

    }
    return sipmVol;
  }

  // ── Legacy mat build (original code path, for debug comparison) ──

  dd4hep::Assembly SciFiBuild::build_mat_legacy( double layerMatWidth ) {
    dd4hep::Assembly matAsm( "lvSciFiMatLegacy" );

    double mat_halfw    = layerMatWidth / 2.0;
    double x_dist       = ( 0.275 / 0.250 ) * 2.0 * fiber_radius;
    double y_dist       = ( 0.210 / 0.250 ) * 2.0 * fiber_radius;
    double mat_half_h   = 0.5 * ( n_layers * y_dist + 2.0 * fiber_radius ) + 0.2 * dd4hep::mm;
    double mat_half_len = fiber_length / 2.0;

    dd4hep::Material matMat = description.material( "EpoxyTi02" );
    dd4hep::Box      matSolid( mat_halfw, mat_half_h, mat_half_len );
    dd4hep::Volume   matVol( "lvSciFiMatSlab2", matSolid, matMat );
    matVol.setVisAttributes( description, "SciFi:MatVis" );

    int    n_fibers_x   = (int)std::floor( 2.0 * ( mat_halfw - fiber_radius / 2.0 ) / x_dist );
    int    n_fibers_y   = n_layers;
    double center_idx_x = ( n_fibers_x - 1.0 ) / 2.0;
    double center_idx_y = ( n_fibers_y - 1.0 ) / 2.0;

    for ( int j = 0; j < n_fibers_y; ++j ) {
      double x_displ = ( j % 2 == 0 ) ? -x_dist / 4.0 : x_dist / 4.0;
      double y_pos   = ( center_idx_y - j ) * y_dist;
      for ( int k = 0; k < n_fibers_x; ++k ) {
        double x_pos = ( k - center_idx_x ) * x_dist + x_displ;
        build_fiber( matVol, x_pos, y_pos, 0.0, mat_half_len );
      }
    }

    matAsm.placeVolume( matVol );

    double sipm_half_z = ( pixel_thickness + strip_thickness + air_gap_sensitive ) / 2.0;
    dd4hep::Volume sipmVol = build_sipm();

    dd4hep::PlacedVolume sipm1PV = matAsm.placeVolume( sipmVol,
        dd4hep::Transform3D( dd4hep::RotationY( M_PI ),
                             dd4hep::Position( 0, 0, -( mat_half_len + sipm_half_z ) ) ) );
    sipm1PV.addPhysVolID( "side", 0 );
    dd4hep::PlacedVolume sipm2PV = matAsm.placeVolume( sipmVol,
        dd4hep::Transform3D( dd4hep::RotationY( 0.0 ),
                             dd4hep::Position( 0, 0, +( mat_half_len + sipm_half_z ) ) ) );
    sipm2PV.addPhysVolID( "side", 1 );

    dd4hep::printout( dd4hep::INFO, "SciFi-geo",
        "+++ Built legacy mat: nFibersX=%d nFibersY=%d", n_fibers_x, n_fibers_y );

    return matAsm;
  }

  // ── Build one mat assembly (twisted or straight slab + two SiPMs) ──
  // twistAngle = 0 → straight mat
  // twistAngle ≠ 0 → twisted barrel mat (EightPointSolid, tilted fibers)

  dd4hep::Assembly SciFiBuild::build_mat( double twistAngle, double layerMatWidth,
                                           double bendAngle, int direction,
                                           double fiberLen ) {
    dd4hep::Assembly matAsm( "lvSciFiMat" );

    double mat_halfw    = layerMatWidth / 2.0;
    double x_dist       = ( 0.275 / 0.250 ) * 2.0 * fiber_radius;
    double y_dist       = ( 0.210 / 0.250 ) * 2.0 * fiber_radius;
    double mat_half_h   = 0.5 * ( n_layers * y_dist + 2.0 * fiber_radius ) + 0.2 * dd4hep::mm;
    double mat_half_len = ( fiberLen > 0.0 ? fiberLen : fiber_length ) / 2.0;

    double dx = mat_halfw;
    double dy = mat_half_h;
    bool twisted = std::abs( twistAngle ) > 1e-9;

    // ── Slab solid: EightPointSolid (Arb8) when twisted, Box when straight ──
    dd4hep::Material matMat = description.material( "EpoxyTi02" );
    dd4hep::Solid slabSolid;

    if ( twisted ) {
      double c = std::cos( twistAngle / 2.0 );
      double s = std::sin( twistAngle / 2.0 );

      // Bottom face (z = -dz), rotated by -φ/2
      // Top face    (z = +dz), rotated by +φ/2
      double vertices[16];
      vertices[0]  = -dx * c - dy * s;  vertices[1]  =  dx * s - dy * c;
      vertices[2]  =  dx * c - dy * s;  vertices[3]  = -dx * s - dy * c;
      vertices[4]  =  dx * c + dy * s;  vertices[5]  = -dx * s + dy * c;
      vertices[6]  = -dx * c + dy * s;  vertices[7]  =  dx * s + dy * c;
      vertices[8]  = -dx * c + dy * s;  vertices[9]  = -dx * s - dy * c;
      vertices[10] =  dx * c + dy * s;  vertices[11] =  dx * s - dy * c;
      vertices[12] =  dx * c - dy * s;  vertices[13] =  dx * s + dy * c;
      vertices[14] = -dx * c - dy * s;  vertices[15] = -dx * s + dy * c;

      slabSolid = dd4hep::EightPointSolid( mat_half_len, vertices );
    } else {
      slabSolid = dd4hep::Box( dx, dy, mat_half_len );
    }

    dd4hep::Volume slabVol( "lvSciFiMatSlab2", slabSolid, matMat );
    slabVol.setVisAttributes( description, "SciFi:MatVis" );

    // ── Fiber placement ──

    int    n_fibers_x   = (int)std::floor( 2.0 * ( mat_halfw - fiber_radius / 2.0 ) / x_dist );
    int    n_fibers_y   = n_layers;
    double center_idx_x = ( n_fibers_x - 1.0 ) / 2.0;
    double center_idx_y = ( n_fibers_y - 1.0 ) / 2.0;

    for ( int j = 0; j < n_fibers_y; ++j ) {
      double x_displ = ( j % 2 == 0 ) ? -x_dist / 4.0 : x_dist / 4.0;
      double y_pos   = ( center_idx_y - j ) * y_dist;
      for ( int k = 0; k < n_fibers_x; ++k ) {
        double x_pos = ( k - center_idx_x ) * x_dist + x_displ;
        build_fiber( slabVol, x_pos, y_pos, twistAngle, mat_half_len );
      }
    }


    // Record fiber positions for this mat type (deduplicate by n_fibers_x)
    {
      auto it = m_nfibx_to_mapIdx.find(n_fibers_x);
      if (it != m_nfibx_to_mapIdx.end()) {
        m_lastMapIdx = it->second;
      } else {
        SciFi::FiberMap fiberMap;
        fiberMap.n_fibers_x = n_fibers_x;
        fiberMap.n_fibers_y = n_fibers_y;
        fiberMap.x_dist = x_dist;
        fiberMap.y_dist = y_dist;
        fiberMap.mat_width = layerMatWidth;

        int fID = 0;
        for (int fj = 0; fj < n_fibers_y; ++fj) {
          double fx_displ = (fj % 2 == 0) ? -x_dist / 4.0 : x_dist / 4.0;
          double fy_pos   = (center_idx_y - fj) * y_dist;
          for (int fk = 0; fk < n_fibers_x; ++fk) {
            double fx_pos = (fk - center_idx_x) * x_dist + fx_displ;
            fiberMap.fibers.push_back({fID, fx_pos, fy_pos});
            ++fID;
          }
        }

        m_lastMapIdx = (int)m_fiberMaps.size();
        m_nfibx_to_mapIdx[n_fibers_x] = m_lastMapIdx;
        m_fiberMaps.push_back(std::move(fiberMap));

        dd4hep::printout(dd4hep::INFO, "SciFi-geo",
            "+++ Built fiber map %d: %d fibers (%dx%d), x_dist=%.4f y_dist=%.4f",
            m_lastMapIdx, fID, n_fibers_x, n_fibers_y, x_dist, y_dist);
      }
    }

    // ── Slab placement with helix tilt (matches G4: rotSlab2.rotateY(bendAngle * dir)) ──
    double dir_d = (double)direction;
    dd4hep::Rotation3D rotSlab2( dd4hep::RotationY( bendAngle * dir_d ) );
    matAsm.placeVolume( slabVol, dd4hep::Transform3D( rotSlab2, dd4hep::Position( 0, 0, 0 ) ) );

    // ── SiPM arrays at both ends ──
    // No flex sections → SiPMs sit flush against the twisted slab faces.
    // In slab-local: -z face twisted by -φ/2, +z face by +φ/2.
    // EP1: RotZ(-φ/2) * RotX(π) — twist to match face, flip Z (face outward) while preserving X
    // EP2: RotZ(+φ/2)           — twist to match face, naturally faces +z
    // Then rotSlab2 takes both to assembly frame.

    double sipm_half_z = ( pixel_thickness + strip_thickness + air_gap_sensitive ) / 2.0;
    dd4hep::Volume sipmVol = build_sipm();

    // EP1 (SiPM at -z end)
    dd4hep::Rotation3D rotEP1 = rotSlab2
        * dd4hep::Rotation3D( dd4hep::RotationZ( -twistAngle / 2.0 ) )
        * dd4hep::Rotation3D( dd4hep::RotationX( M_PI ) );
    ROOT::Math::XYZVector posEP1_v = rotSlab2(
        ROOT::Math::XYZVector( 0, 0, -( mat_half_len + sipm_half_z ) ) );
    dd4hep::Transform3D tr_ep1( rotEP1, dd4hep::Position( posEP1_v.x(), posEP1_v.y(), posEP1_v.z() ) );

    // EP2 (SiPM at +z end)
    dd4hep::Rotation3D rotEP2 = rotSlab2
        * dd4hep::Rotation3D( dd4hep::RotationZ( twistAngle / 2.0 ) );
    ROOT::Math::XYZVector posEP2_v = rotSlab2(
        ROOT::Math::XYZVector( 0, 0, +( mat_half_len + sipm_half_z ) ) );
    dd4hep::Transform3D tr_ep2( rotEP2, dd4hep::Position( posEP2_v.x(), posEP2_v.y(), posEP2_v.z() ) );

    dd4hep::PlacedVolume sipm1PV = matAsm.placeVolume( sipmVol, tr_ep1 );
    sipm1PV.addPhysVolID( "side", 0 );
    dd4hep::PlacedVolume sipm2PV = matAsm.placeVolume( sipmVol, tr_ep2 );
    sipm2PV.addPhysVolID( "side", 1 );

    // dd4hep::printout( dd4hep::INFO, "SciFi-geo",
    //     "+++ Built mat: twist=%.3f deg  bend=%.3f deg  dir=%+d  nFibersX=%d nFibersY=%d",
    //     twistAngle * 180.0 / M_PI, bendAngle * 180.0 / M_PI, direction,
    //     n_fibers_x, n_fibers_y );

    return matAsm;
  }

  // ── Place all mats for one barrel layer around the circumference ──
  // Mirrors G4 PlaceFullBarrelLayer → PlaceSingleBarrelMat

  void SciFiBuild::build_barrel_layer( dd4hep::Volume motherVol,
                                        const BarrelLayerConfig& cfg, int layerIdx ) {
    double twistAngle = (double)cfg.direction * cfg.total_twist;
    dd4hep::Assembly matAsm = build_mat( twistAngle, cfg.mat_width,
                                          cfg.helix_angle, cfg.direction );
    m_layerToMapIdx[layerIdx] = m_lastMapIdx;

    dd4hep::printout( dd4hep::INFO, "SciFi-geo",
        "+++ Placing %d barrel mat(s) for layer %d at R=%.1f mm",
        cfg.n_sides, layerIdx, cfg.in_radius / dd4hep::mm );

    for ( int i = 0; i < cfg.n_sides; ++i ) {
      double phi_start = i * cfg.internal_angle;
      double phi_mid   = phi_start + (double)cfg.direction * cfg.total_twist / 2.0;

      dd4hep::RotationZ rot( phi_mid + M_PI / 2.0 );
      dd4hep::Position  pos( cfg.in_radius * std::cos( phi_mid ),
                             cfg.in_radius * std::sin( phi_mid ), 0.0 );

      dd4hep::PlacedVolume pv = motherVol.placeVolume( matAsm, dd4hep::Transform3D( rot, pos ) );
      pv.addPhysVolID( "layer", layerIdx );
      pv.addPhysVolID( "mat", i );
    }
  }

  // ── Place one endcap layer: tile mats in the transverse direction ──
  // Mirrors G4 PlaceEndCapLayer.  Fibers run along one global axis,
  // mats tile along the other.  A square beam hole is cut from the centre;
  // mats overlapping the hole are trimmed, and cross-arm short-fiber mats
  // fill the gap on each side.

  void SciFiBuild::build_endcap_layer( dd4hep::Volume motherVol, const EndCapLayerConfig& cfg ) {
    double fullFiberLen = cfg.endcap_half * 2.0;

    // Orientation rotation: mat-local X=tiling, Y=stack, Z=fiber
    // fiberAlongX: local Z → global X, local X → global Y
    // fiberAlongY: local Z → global Y, local X → global X
    dd4hep::Rotation3D R_layer;
    if ( cfg.fiber_along_x ) {
      R_layer = dd4hep::Rotation3D( dd4hep::RotationX( M_PI / 2.0 ) )
              * dd4hep::Rotation3D( dd4hep::RotationY( M_PI / 2.0 ) );
    } else {
      R_layer = dd4hep::Rotation3D( dd4hep::RotationX( -M_PI / 2.0 ) );
    }

    dd4hep::printout( dd4hep::INFO, "SciFi-geo",
        "+++ Placing endcap layer %d: z=%.1f mm  nMats=%d  fiber=%s  beamHole=%.1f mm",
        cfg.layer_index, cfg.z_position / dd4hep::mm, cfg.n_mats,
        cfg.fiber_along_x ? "X" : "Y", cfg.beam_hole_half * 2.0 / dd4hep::mm );

    int subIdx = 0;

    for ( int k = 0; k < cfg.n_mats; ++k ) {
      double xOffset = ( k - ( cfg.n_mats - 1 ) / 2.0 ) * 2.0 * cfg.mat_half_width;
      double lo = xOffset - cfg.mat_half_width;
      double hi = xOffset + cfg.mat_half_width;

      struct Piece { double center, hw; };
      std::vector<Piece> pieces;

      bool overlapsHole = ( cfg.beam_hole_half > 0.0 ) &&
                          ( lo < cfg.beam_hole_half ) && ( hi > -cfg.beam_hole_half );

      if ( !overlapsHole ) {
        pieces.push_back( { xOffset, cfg.mat_half_width } );
      } else {
        if ( lo < -cfg.beam_hole_half ) {
          double hw = ( -cfg.beam_hole_half - lo ) / 2.0;
          pieces.push_back( { lo + hw, hw } );
        }
        if ( hi > cfg.beam_hole_half ) {
          double hw = ( hi - cfg.beam_hole_half ) / 2.0;
          pieces.push_back( { cfg.beam_hole_half + hw, hw } );
        }
      }

      for ( const auto& piece : pieces ) {
        double pieceWidth = piece.hw * 2.0;
        dd4hep::Assembly matAsm = build_mat( 0.0, pieceWidth, 0.0, 1, fullFiberLen );
        if (m_layerToMapIdx.find(cfg.layer_index) == m_layerToMapIdx.end())
          m_layerToMapIdx[cfg.layer_index] = m_lastMapIdx;

        ROOT::Math::XYZVector localOff( piece.center, 0.0, 0.0 );
        ROOT::Math::XYZVector globalOff = R_layer( localOff );
        dd4hep::Position pos( globalOff.x(), globalOff.y(),
                              globalOff.z() + cfg.z_position );

        dd4hep::PlacedVolume pv = motherVol.placeVolume(
            matAsm, dd4hep::Transform3D( R_layer, pos ) );
        pv.addPhysVolID( "layer", cfg.layer_index );
        pv.addPhysVolID( "mat", subIdx );
        ++subIdx;
      }

      // Cross-arm mats: inside the beam-hole tiling strip, fill with
      // shorter-fiber mats running from beam-hole edge to endcap edge.
      if ( overlapsHole && cfg.endcap_half > cfg.beam_hole_half ) {
        double innerLo = std::max( lo, -cfg.beam_hole_half );
        double innerHi = std::min( hi,  cfg.beam_hole_half );
        if ( innerHi > innerLo ) {
          double innerHW     = ( innerHi - innerLo ) / 2.0;
          double innerCenter = ( innerLo + innerHi ) / 2.0;
          double fiberHalf   = ( cfg.endcap_half - cfg.beam_hole_half ) / 2.0;
          double fiberCenter = cfg.beam_hole_half + fiberHalf;
          double shortFiberLen = fiberHalf * 2.0;

          for ( int fside = -1; fside <= 1; fside += 2 ) {
            double fiberOff = fside * fiberCenter;
            dd4hep::Assembly cfAsm = build_mat( 0.0, innerHW * 2.0, 0.0, 1, shortFiberLen );
            if (m_layerToMapIdx.find(cfg.layer_index) == m_layerToMapIdx.end())
              m_layerToMapIdx[cfg.layer_index] = m_lastMapIdx;

            ROOT::Math::XYZVector localOff( innerCenter, 0.0, fiberOff );
            ROOT::Math::XYZVector globalOff = R_layer( localOff );
            dd4hep::Position pos( globalOff.x(), globalOff.y(),
                                  globalOff.z() + cfg.z_position );

            dd4hep::PlacedVolume pv = motherVol.placeVolume(
                cfAsm, dd4hep::Transform3D( R_layer, pos ) );
            pv.addPhysVolID( "layer", cfg.layer_index );
            pv.addPhysVolID( "mat", subIdx );
            ++subIdx;
          }
        }
      }
    }

    dd4hep::printout( dd4hep::INFO, "SciFi-geo",
        "+++ Placed %d endcap mat piece(s) for layer %d", subIdx, cfg.layer_index );
  }

  // ── Place a single debug mat at arbitrary position/orientation ──

  void SciFiBuild::build_debug_layer( dd4hep::Volume motherVol, const DebugLayerConfig& cfg ) {
    dd4hep::Assembly matAsm = cfg.use_legacy
        ? build_mat_legacy( cfg.mat_width )
        : build_mat( cfg.twist_angle, cfg.mat_width );

    dd4hep::RotationZYX rot( cfg.rot_z, cfg.rot_y, cfg.rot_x );
    dd4hep::Position    pos( cfg.x, cfg.y, cfg.z );

    dd4hep::PlacedVolume pv = motherVol.placeVolume( matAsm, dd4hep::Transform3D( rot, pos ) );
    pv.addPhysVolID( "mat", 0 );
  }

  // ── Top-level detector build ──

  void SciFiBuild::build_detector() {
    dd4hep::PlacedVolume pv;
    dd4hep::Assembly     scifi_vol( "lvSciFi" );

    scifi_vol.setVisAttributes( description.invisible() );
    sensitive.setType( "tracker" );
    load( x_det, "include" );

    for ( int li = 0; li < (int)m_barrel_layers.size(); ++li ) {
      dd4hep::Assembly layerAsm( "lvSciFiBarrelLayer" + std::to_string( li ) );
      build_barrel_layer( layerAsm, m_barrel_layers[li], li );
      scifi_vol.placeVolume( layerAsm );
    }

    for ( int ei = 0; ei < (int)m_endcap_layers.size(); ++ei ) {
      dd4hep::Assembly ecAsm( "lvSciFiEndcap" + std::to_string( ei ) );
      build_endcap_layer( ecAsm, m_endcap_layers[ei] );
      scifi_vol.placeVolume( ecAsm );
    }

    for ( const auto& dbg : m_debug_layers )
      build_debug_layer( scifi_vol, dbg );

    pv = placeDetector( scifi_vol );
    pv.addPhysVolID( "system", id );

    // Attach fiber maps to DetElement for digitizer and tracking
    auto* fmc = new SciFi::FiberMapCollection();
    fmc->maps = std::move(m_fiberMaps);
    fmc->layerToMapIdx = std::move(m_layerToMapIdx);

    detector.addExtension<SciFi::FiberMapCollection>(fmc);

    dd4hep::printout(dd4hep::INFO, "SciFi-geo",
        "+++ Attached %d fiber map(s), %d layer mappings to DetElement",
        (int)fmc->maps.size(), (int)fmc->layerToMapIdx.size());

  }
} // namespace

static dd4hep::Ref_t create_element( dd4hep::Detector& description, xml_h e, dd4hep::SensitiveDetector sens_det ) {
  SciFiBuild builder( description, e, sens_det );
  builder.build_detector();
  return builder.detector;
}
DECLARE_DETELEMENT( LHCb_SciFi_geo_v1_0, create_element )
