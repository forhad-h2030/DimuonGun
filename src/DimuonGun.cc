#include "DimuonGun.h"
#include <cmath>
#include "TFile.h"
#include "TH2F.h"
#include <g4main/PHG4Particlev2.h>
#include <g4main/PHG4InEvent.h>
#include "g4main/PHG4VtxPoint.h"
#include "g4main/PHG4TruthInfoContainer.h"
#include <fun4all/Fun4AllReturnCodes.h>
#include <phool/getClass.h>
#include <phool/recoConsts.h>
#include <phool/PHCompositeNode.h>
#include <phool/PHIODataNode.h>
#include <interface_main/SQEvent_v1.h>
#include <interface_main/SQMCEvent_v1.h>
#include <Geant4/G4ParticleTable.hh>
#include <Geant4/G4ParticleDefinition.hh>
#include <gsl/gsl_randist.h>
#include <cstdlib>
#include <cmath>
#include <cassert>

#include <E906LegacyVtxGen/SQPrimaryVertexGen.h>

using namespace std;

// Constructor
DimuonGun::DimuonGun(const string &name)
  : PHG4ParticleGeneratorBase(name),
    _particle_codes(),
    _particle_names(),
    _vertex_func_x(Uniform),
    _vertex_func_y(Uniform),
    _vertex_func_z(Uniform),
    _t0(0.0),
    _vertex_x(0.0),
    _vertex_y(0.0),
    _vertex_z(0.0),
    _vertex_width_x(0.0),
    _vertex_width_y(0.0),
    _vertex_width_z(0.0),
    _vertex_offset_x(0.0),
    _vertex_offset_y(0.0),
    _vertex_offset_z(0.0),
    _vertex_size_func_r(Uniform),
    _vertex_size_mean(0.0),
    _vertex_size_width(0.0),
    _eta_min(-1.25),
    _eta_max(1.25),
    _phi_min(-M_PI),
    _phi_max(M_PI),
    _pt_min(0.0),
    _pt_max(5.0),
    _pt_gaus_width(0.0),
    _p_min(0.0),
    _p_max(NAN),
    _p_gaus_width(NAN),
    _px_min(NAN), _px_max(NAN),
    _py_min(NAN), _py_max(NAN),
    _pz_min(NAN), _pz_max(NAN),
    _theta_max(NAN),
    _px_par1_min(-6.0),  _px_par1_max(6.0),
    _py_par1_min(-4.0),  _py_par1_max(4.0),
    _pz_par1_min(10.0),  _pz_par1_max(100.0),
    _px_par2_min(-6.0),  _px_par2_max(6.0),
    _py_par2_min(-4.0),  _py_par2_max(4.0),
    _pz_par2_min(10.0),  _pz_par2_max(100.0),
    _eventcount(0),
    _ineve(nullptr),
    _evt(nullptr),
    _mcevt(nullptr),
    hProb(nullptr),
    _normFlowFile(nullptr),
    _hMomentumMap(nullptr),
    gen_with_exp_pdf(false),
    _legacy_vertexgenerator(false),
    _bend_lo_pos(-1.0),
    _bend_hi_pos( 1.0),
    _bend_lo_neg(-1.0),
    _bend_hi_neg( 1.0),
    _apply_bend_cut(false),
    _apply_dimuon_pz_cut(true)
{
  _vertexGen = new SQPrimaryVertexGen();
}

// Particle registration helpers
void DimuonGun::add_particles(const std::string &name, const unsigned int num) {
  _particle_names.push_back(std::make_pair(name, num));
}

void DimuonGun::add_particles(const int pid, const unsigned int num) {
  _particle_codes.push_back(std::make_pair(pid, num));
}

// Simple setters
void DimuonGun::set_t0(const double t0)                  { _t0 = t0; }

void DimuonGun::set_eta_range(const double min, const double max) {
  if (min > max) { cout << "DimuonGun: bad eta range" << endl; return; }
  _eta_min = min; _eta_max = max;
}

void DimuonGun::set_phi_range(const double min, const double max) {
  if (min > max) { cout << "DimuonGun: bad phi range" << endl; return; }
  _phi_min = min; _phi_max = max;
}

void DimuonGun::set_pt_range(const double min, const double max, const double pt_gaus_width) {
  if (min > max) { cout << "DimuonGun: bad pt range" << endl; return; }
  assert(pt_gaus_width >= 0);
  _pt_min = min; _pt_max = max; _pt_gaus_width = pt_gaus_width;
  _p_min = NAN; _p_max = NAN; _p_gaus_width = NAN;
}

void DimuonGun::set_p_range(const double min, const double max, const double p_gaus_width) {
  if (min > max) { cout << "DimuonGun: bad p range" << endl; return; }
  assert(p_gaus_width >= 0);
  _pt_min = NAN; _pt_max = NAN; _pt_gaus_width = NAN;
  _p_min = min; _p_max = max; _p_gaus_width = p_gaus_width;
}

void DimuonGun::set_vertex_distribution_function(FUNCTION x, FUNCTION y, FUNCTION z) {
  _vertex_func_x = x; _vertex_func_y = y; _vertex_func_z = z;
}

void DimuonGun::set_vertex_distribution_mean(const double x, const double y, const double z) {
  _vertex_x = x; _vertex_y = y; _vertex_z = z;
}

void DimuonGun::set_vertex_distribution_width(const double x, const double y, const double z) {
  _vertex_width_x = x; _vertex_width_y = y; _vertex_width_z = z;
}

void DimuonGun::set_existing_vertex_offset_vector(const double x, const double y, const double z) {
  _vertex_offset_x = x; _vertex_offset_y = y; _vertex_offset_z = z;
}

void DimuonGun::set_vertex_size_function(FUNCTION r)                    { _vertex_size_func_r = r; }
void DimuonGun::set_vertex_size_parameters(const double mean, const double width) {
  _vertex_size_mean = mean; _vertex_size_width = width;
}

void DimuonGun::set_pxpypz_range(const double x_min, const double x_max,
                                  const double y_min, const double y_max,
                                  const double z_min, const double z_max) {
  _px_min = x_min; _px_max = x_max;
  _py_min = y_min; _py_max = y_max;
  _pz_min = z_min; _pz_max = z_max;
}

void DimuonGun::set_par1_pxpypz_range(const double x_min, const double x_max,
                                       const double y_min, const double y_max,
                                       const double z_min, const double z_max) {
  _px_par1_min = x_min; _px_par1_max = x_max;
  _py_par1_min = y_min; _py_par1_max = y_max;
  _pz_par1_min = z_min; _pz_par1_max = z_max;
}

void DimuonGun::set_par2_pxpypz_range(const double x_min, const double x_max,
                                       const double y_min, const double y_max,
                                       const double z_min, const double z_max) {
  _px_par2_min = x_min; _px_par2_max = x_max;
  _py_par2_min = y_min; _py_par2_max = y_max;
  _pz_par2_min = z_min; _pz_par2_max = z_max;
}

void DimuonGun::set_max_opening_angle(const double x_max)  { _theta_max = x_max; }
void DimuonGun::set_max_muon_angle_with_z(const double x_max) { _theta_mu_max = x_max; }

// InitRun
int DimuonGun::InitRun(PHCompositeNode *topNode) {

  if (gen_with_exp_pdf) {
    _normFlowFile = TFile::Open("NormMomentumMap.root");
    if (!_normFlowFile || _normFlowFile->IsZombie()) {
      cout << PHWHERE << "::Error - cannot open NormMomentumMap.root" << endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
    _hMomentumMap = dynamic_cast<THnSparseD*>(_normFlowFile->Get("MomentumMap"));
    if (!_hMomentumMap) {
      cout << PHWHERE << "::Error - MomentumMap histogram not found" << endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
    if (_hMomentumMap->GetNdimensions() != 6) {
      cout << PHWHERE << "::Error - MomentumMap must have 6 dimensions" << endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
  }

  if ((_vertex_func_x != Uniform) && (_vertex_func_x != Gaus)) {
    cout << PHWHERE << "::Error - unknown vertex distribution function (x)" << endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  if ((_vertex_func_y != Uniform) && (_vertex_func_y != Gaus)) {
    cout << PHWHERE << "::Error - unknown vertex distribution function (y)" << endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  if ((_vertex_func_z != Uniform) && (_vertex_func_z != Gaus)) {
    cout << PHWHERE << "::Error - unknown vertex distribution function (z)" << endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  // --- Node tree ---
  PHNodeIterator iter(topNode);
  PHCompositeNode *dstNode = dynamic_cast<PHCompositeNode*>(
      iter.findFirst("PHCompositeNode", "DST"));
  if (!dstNode) {
    cout << PHWHERE << "DST Node missing.  ABORTRUN." << endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  _ineve = findNode::getClass<PHG4InEvent>(topNode, "PHG4INEVENT");
  if (!_ineve) {
    _ineve = new PHG4InEvent();
    dstNode->addNode(new PHIODataNode<PHObject>(_ineve, "PHG4INEVENT", "PHObject"));
  }
  _evt = findNode::getClass<SQEvent>(topNode, "SQEvent");
  if (!_evt) {
    _evt = new SQEvent_v1();
    dstNode->addNode(new PHIODataNode<PHObject>(_evt, "SQEvent", "PHObject"));
  }
  _mcevt = findNode::getClass<SQMCEvent>(topNode, "SQMCEvent");
  if (!_mcevt) {
    _mcevt = new SQMCEvent_v1();
    dstNode->addNode(new PHIODataNode<PHObject>(_mcevt, "SQMCEvent", "PHObject"));
  }

  if (verbosity > 0) {
    cout << "================ DimuonGun::InitRun() ======================" << endl;
    cout << " Random seed = " << get_seed() << endl;
    cout << " Particles:" << endl;
    for (unsigned int i = 0; i < _particle_codes.size(); ++i)
      cout << "    pid=" << _particle_codes[i].first << " x" << _particle_codes[i].second << endl;
    for (unsigned int i = 0; i < _particle_names.size(); ++i)
      cout << "    " << _particle_names[i].first << " x" << _particle_names[i].second << endl;
    if (_apply_bend_cut) {
      cout << " Bend cut (mu+): [" << _bend_lo_pos << ", " << _bend_hi_pos << "]" << endl;
      cout << " Bend cut (mu-): [" << _bend_lo_neg << ", " << _bend_hi_neg << "]" << endl;
    }
    cout << " Dimuon pz < BEAM_ENERGY cut: " << (_apply_dimuon_pz_cut ? "enabled" : "disabled") << endl;
    cout << " NOTE: Both muons share the same vertex (dimuon gun mode)." << endl;
    cout << "=============================================================" << endl;
  }

  // --- Convert pid codes to names ---
  for (unsigned int i = 0; i < _particle_codes.size(); ++i) {
    int pdgcode         = _particle_codes[i].first;
    unsigned int count  = _particle_codes[i].second;
    string pdgname      = get_pdgname(pdgcode);
    _particle_names.push_back(make_pair(pdgname, count));
  }

  _vertexGen->InitRun(topNode);

  // --- Persist generator settings in recoConsts ---
  recoConsts* rc = recoConsts::instance();
  ostringstream oss;
  for (unsigned int ii = 0; ii < _particle_names.size(); ++ii) {
    if (ii > 0) oss << ":";
    oss << _particle_names[ii].first << "*" << _particle_names[ii].second;
  }
  rc->set_CharFlag("PHG4SEG_" + Name() + "_PARTICLES", oss.str());

  if (!std::isnan(_px_min)) {
    rc->set_DoubleFlag("PHG4SEG_" + Name() + "_PX_MIN", _px_min);
    rc->set_DoubleFlag("PHG4SEG_" + Name() + "_PX_MAX", _px_max);
    rc->set_DoubleFlag("PHG4SEG_" + Name() + "_PY_MIN", _py_min);
    rc->set_DoubleFlag("PHG4SEG_" + Name() + "_PY_MAX", _py_max);
    rc->set_DoubleFlag("PHG4SEG_" + Name() + "_PZ_MIN", _pz_min);
    rc->set_DoubleFlag("PHG4SEG_" + Name() + "_PZ_MAX", _pz_max);
  }
  if (!_legacy_vertexgenerator) {
    rc->set_IntFlag   ("PHG4SEG_" + Name() + "_VTX_FUNC_X"  , _vertex_func_x);
    rc->set_IntFlag   ("PHG4SEG_" + Name() + "_VTX_FUNC_Y"  , _vertex_func_y);
    rc->set_IntFlag   ("PHG4SEG_" + Name() + "_VTX_FUNC_Z"  , _vertex_func_z);
    rc->set_DoubleFlag("PHG4SEG_" + Name() + "_VTX_X"       , _vertex_x);
    rc->set_DoubleFlag("PHG4SEG_" + Name() + "_VTX_Y"       , _vertex_y);
    rc->set_DoubleFlag("PHG4SEG_" + Name() + "_VTX_Z"       , _vertex_z);
    rc->set_DoubleFlag("PHG4SEG_" + Name() + "_VTX_WIDTH_X" , _vertex_width_x);
    rc->set_DoubleFlag("PHG4SEG_" + Name() + "_VTX_WIDTH_Y" , _vertex_width_y);
    rc->set_DoubleFlag("PHG4SEG_" + Name() + "_VTX_WIDTH_Z" , _vertex_width_z);
    rc->set_DoubleFlag("PHG4SEG_" + Name() + "_VTX_OFFSET_X", _vertex_offset_x);
    rc->set_DoubleFlag("PHG4SEG_" + Name() + "_VTX_OFFSET_Y", _vertex_offset_y);
    rc->set_DoubleFlag("PHG4SEG_" + Name() + "_VTX_OFFSET_Z", _vertex_offset_z);
  }

  return Fun4AllReturnCodes::EVENT_OK;
}

// ---------------------------------------------------------------------------
// process_event
// ---------------------------------------------------------------------------
int DimuonGun::process_event(PHCompositeNode *topNode) {
  if (verbosity > 0)
    cout << "===== DimuonGun::process_event() =====" << endl;

  if (!_ineve || !_evt || !_mcevt) {
    cout << PHWHERE << "::Error - PHG4InEvent, SQEvent, or SQMCEvent is null" << endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  if (_particle_names.size() != 2) {
    cout << PHWHERE << "::Error - Exactly 2 particle species required (mu+ and mu-), got "
         << _particle_names.size() << endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  // ---------------------------------------------------------------
  // Step 1: Generate ONE shared vertex for both muons.
  // ---------------------------------------------------------------
  if (_legacy_vertexgenerator) {
    TVector3 vtx = _vertexGen->generateVertex();
    vtx_x = vtx.X();
    vtx_y = vtx.Y();
    vtx_z = vtx.Z();
  } else if (!ReuseExistingVertex(topNode)) {
    vtx_x = smearvtx(_vertex_x, _vertex_width_x, _vertex_func_x);
    vtx_y = smearvtx(_vertex_y, _vertex_width_y, _vertex_func_y);
    vtx_z = smearvtx(_vertex_z, _vertex_width_z, _vertex_func_z);
  }
  vtx_x += _vertex_offset_x;
  vtx_y += _vertex_offset_y;
  vtx_z += _vertex_offset_z;

  if (verbosity > 0)
    cout << "DimuonGun: shared vertex = (" << vtx_x << ", " << vtx_y << ", " << vtx_z << ") cm" << endl;

  if (vtx_z < -690) {
    cout << PHWHERE << "::Error - Vertex z = " << vtx_z << " < -690 cm" << endl;
    return Fun4AllReturnCodes::ABORTEVENT;
  }

  // Apply optional vertex-size smearing once and register a single vertex.
  // Both mu+ and mu- will reference this same vtxindex.
  int vtxindex = -1;
  if ((_vertex_size_width > 0.0) || (_vertex_size_mean != 0.0)) {
    if (!RandomGenerator) {
      cout << PHWHERE << "::Error - RandomGenerator is null" << endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
    double r = smearvtx(_vertex_size_mean, _vertex_size_width, _vertex_size_func_r);
    double dx = 0.0, dy = 0.0, dz = 0.0;
    gsl_ran_dir_3d(RandomGenerator, &dx, &dy, &dz);
    vtxindex = _ineve->AddVtx(vtx_x + r * dx,
                               vtx_y + r * dy,
                               vtx_z + r * dz, _t0);
  } else {
    vtxindex = _ineve->AddVtx(vtx_x, vtx_y, vtx_z, _t0);
  }

  // ---------------------------------------------------------------
  // Step 2: Generate momenta for both muons.
  // ---------------------------------------------------------------
  TLorentzVector muon1, muon2;  // mu+ (counter=1), mu- (counter=2)
  int trackid = -1;

  for (unsigned int i = 0; i < _particle_names.size(); ++i) {
    int muon_counter       = static_cast<int>(i) + 1; // 1 = mu+, 2 = mu-
    std::string pdgname    = _particle_names[i].first;
    int pdgcode            = get_pdgcode(pdgname);
    if (pdgcode == 0) {
      cout << PHWHERE << "::Error - Invalid PDG code for particle " << pdgname << endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
    unsigned int nparticles = _particle_names[i].second;

    for (unsigned int j = 0; j < nparticles; ++j) {
      ++trackid;

      double px = 0., py = 0., pz = 0.;
      if (gen_with_exp_pdf) {
        if (!GenerateMomentumWithExpPDF(muon_counter, px, py, pz))
          return Fun4AllReturnCodes::ABORTRUN;
      } else {
        if (!GenerateMomentumWithoutExpPDF(muon_counter, pdgcode, muon1, muon2, px, py, pz))
          return Fun4AllReturnCodes::ABORTEVENT;
      }

      // Cache 4-vectors so the mu- generator can use muon1 for angle/xF cuts.
      if (muon_counter == 1)
        muon1.SetXYZM(px, py, pz, MUON_MASS);
      else
        muon2.SetXYZM(px, py, pz, MUON_MASS);

      double m = get_mass(pdgcode);
      double e = std::sqrt(px*px + py*py + pz*pz + m*m);

      PHG4Particle *particle = new PHG4Particlev2();
      particle->set_track_id(trackid);
      particle->set_vtx_id(vtxindex);   // <-- SAME vertex for both muons
      particle->set_parent_id(0);
      particle->set_name(pdgname);
      particle->set_pid(pdgcode);
      particle->set_px(px);
      particle->set_py(py);
      particle->set_pz(pz);
      particle->set_e(e);

      _ineve->AddParticle(vtxindex, particle);
      if (embedflag != 0) _ineve->AddEmbeddedParticle(particle, embedflag);
    }
  }

  _evt->set_run_id(0);
  _evt->set_spill_id(0);
  _evt->set_event_id(++_eventcount);
  _mcevt->set_cross_section(0.0);
  _mcevt->set_weight(1.0);

  if (verbosity > 0) {
    _ineve->identify();
    cout << "===== DimuonGun::process_event() done =====" << endl;
  }

  return Fun4AllReturnCodes::EVENT_OK;
}

// ---------------------------------------------------------------------------
// End
// ---------------------------------------------------------------------------
int DimuonGun::End(PHCompositeNode *topNode) {
  recoConsts* rc = recoConsts::instance();
  rc->set_IntFlag("PHG4SEG_EVENT_COUNT", _eventcount);
  return Fun4AllReturnCodes::EVENT_OK;
}

// ---------------------------------------------------------------------------
// Momentum generators  (unchanged logic from PHG4E1039TrackPairGen)
// ---------------------------------------------------------------------------
bool DimuonGun::GenerateMomentumWithoutExpPDF(int muon_counter, int pdgcode,
                                               TLorentzVector &muon1, TLorentzVector &muon2,
                                               double &px, double &py, double &pz)
{
  if (!RandomGenerator) {
    cout << PHWHERE << "::Error - RandomGenerator is null" << endl;
    return false;
  }
  if (std::isnan(_theta_max)) {
    cout << PHWHERE << "::Error - _theta_max is not set (NAN)" << endl;
    return false;
  }

  const int max_iterations = 10000;
  int iteration = 0;
  double angle = 0., xF = 0.;

  if (muon_counter == 1) {
    // ---- mu+ ----
    do {
      px = _px_par1_min + (_px_par1_max - _px_par1_min) * gsl_rng_uniform_pos(RandomGenerator);
      py = _py_par1_min + (_py_par1_max - _py_par1_min) * gsl_rng_uniform_pos(RandomGenerator);
      pz = _pz_par1_min + (_pz_par1_max - _pz_par1_min) * gsl_rng_uniform_pos(RandomGenerator);
      muon1.SetXYZM(px, py, pz, MUON_MASS);

      bool pass_pt = (muon1.Pt() >= _pt_min && muon1.Pt() <= _pt_max);
      bool pass_bend = true;
      if (_apply_bend_cut) {
        double bend = px / pz;
        pass_bend = (bend >= _bend_lo_pos && bend <= _bend_hi_pos);
      }

      if (verbosity > 0)
        cout << "mu+ (px,py,pz)=(" << px << "," << py << "," << pz
             << ") Pt=" << muon1.Pt() << " bend=" << px/pz
             << " pass_pt=" << pass_pt << " pass_bend=" << pass_bend << endl;

      if (pass_pt && pass_bend) break;
      ++iteration;
    } while (iteration < max_iterations);

    if (iteration >= max_iterations) {
      cout << PHWHERE << "::Warning - Max iterations for mu+" << endl;
      return false;
    }

  } else if (muon_counter == 2) {
    // ---- mu- ----
    // Pre-compute CMS kinematics (beam + target) once
    TLorentzVector p_beam(0., 0., std::sqrt(BEAM_ENERGY*BEAM_ENERGY - PROTON_MASS*PROTON_MASS), BEAM_ENERGY);
    TLorentzVector p_target(0., 0., 0., PROTON_MASS);
    TLorentzVector p_cms = p_beam + p_target;
    double         s     = p_cms.M2();
    TVector3       bv_cms= p_cms.BoostVector();

    do {
      px = _px_par2_min + (_px_par2_max - _px_par2_min) * gsl_rng_uniform_pos(RandomGenerator);
      py = _py_par2_min + (_py_par2_max - _py_par2_min) * gsl_rng_uniform_pos(RandomGenerator);
      pz = _pz_par2_min + (_pz_par2_max - _pz_par2_min) * gsl_rng_uniform_pos(RandomGenerator);
      muon2.SetXYZM(px, py, pz, MUON_MASS);

      bool pass_pt    = (muon2.Pt() >= _pt_min && muon2.Pt() <= _pt_max);
      angle           = muon1.Vect().Angle(muon2.Vect()) * (180.0 / M_PI);
      bool pass_angle = (angle < _theta_max);

      TLorentzVector p_sum     = muon1 + muon2;
      double         mass      = p_sum.M();
      TLorentzVector p_sum_cms = p_sum;
      p_sum_cms.Boost(-bv_cms);
      xF = 2. * p_sum_cms.Pz() / TMath::Sqrt(s) / (1. - mass*mass / s);
      bool pass_xF   = (xF < 1.0);

      bool pass_bend = true;
      if (_apply_bend_cut) {
        double bend = px / pz;
        pass_bend = (bend >= _bend_lo_neg && bend <= _bend_hi_neg);
      }

      bool pass_dimuon_pz = true;
      if (_apply_dimuon_pz_cut) {
        double dimuon_pz = muon1.Pz() + pz;
        pass_dimuon_pz   = (dimuon_pz < BEAM_ENERGY);
      }

      if (verbosity > 0)
        cout << "mu- (px,py,pz)=(" << px << "," << py << "," << pz
             << ") Pt=" << muon2.Pt() << " angle=" << angle << " xF=" << xF
             << " bend=" << px/pz << " dimuon_pz=" << muon1.Pz()+pz << endl;

      if (pass_pt && pass_angle && pass_xF && pass_bend && pass_dimuon_pz) break;
      ++iteration;
    } while (iteration < max_iterations);

    if (iteration >= max_iterations) {
      cout << PHWHERE << "::Warning - Max iterations for mu-"
           << " Pt=" << muon2.Pt() << " angle=" << angle
           << " xF=" << xF << " bend=" << px/pz
           << " dimuon_pz=" << muon1.Pz()+pz << endl;
      return false;
    }
  }

  return true;
}

bool DimuonGun::GenerateMomentumWithExpPDF(int muon_counter, double &px, double &py, double &pz)
{
  if (!_hMomentumMap) {
    cout << PHWHERE << "::Error - _hMomentumMap is null" << endl;
    return false;
  }

  Double_t point[6];
  _hMomentumMap->GetRandom(point);

  if (muon_counter == 1) {
    px = point[0]; py = point[1]; pz = point[2];   // mu+
  } else {
    px = point[3]; py = point[4]; pz = point[5];   // mu-
  }

  if (verbosity > 0)
    cout << (muon_counter == 1 ? "mu+" : "mu-")
         << " (px,py,pz)=(" << px << "," << py << "," << pz << ")" << endl;

  return true;
}

double DimuonGun::smearvtx(const double position, const double width, FUNCTION dist) const
{
  if (dist == Uniform)
    return (position - width) + 2. * gsl_rng_uniform_pos(RandomGenerator) * width;
  else  // Gaus
    return position + gsl_ran_gaussian(RandomGenerator, width);
}
