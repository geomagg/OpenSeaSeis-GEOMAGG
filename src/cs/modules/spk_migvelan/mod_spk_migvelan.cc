/* Copyright (c) 2026 M. A. Gallotti Guimaraes (COPPE-UFRJ).      */
/* Distributed under the OpenSeaSeis license (see LICENSE).       */
/* Module SPK_MIGVELAN: M. A. Gallotti Guimaraes (COPPE-UFRJ), 2026 */

#include "cseis_includes.h"
#include "csSeismicReader.h"
#include "spk_migvelan_core.h"
#include <cstdio>
#include <cstring>
#include <cmath>
#include <ctime>
#include <string>
#include <vector>
#include <fstream>
#include <algorithm>
#include <sys/stat.h>

using namespace cseis_system;
using namespace cseis_geolib;
using namespace std;
using namespace spk_migvelan;

/**
 * CSEIS - Seabed Seismic Processing System
 * Module: SPK_MIGVELAN
 *
 * Analise de velocidade por focalizacao em profundidade com iteracoes, num modulo so
 * (o que antes era run_atlantis3d.sh / run_frade3d.sh + SPK_3DBCPMIG focus_* + SPK_TAU2VFIX
 * + update3d.py + conv3d.py). Modulo de entrada: le os CRGs da lista 'nodes', um no por vez.
 *
 * Para k = 0 .. NITER-1:
 *   - cada no: leitura, mute (como SPK_MUTE hdr_muts: T0 = profundidade*MUTS_FAC, VEL, LRM),
 *     decimacao para SAMPLE_INT (como SPK_RESAMPLE com razao inteira), migracao 3D com o modelo
 *     VITk (rotinas Fortran do SPK_3DBCPMIG: SPKBSET, SPKBV, SPKBR), imagem e TDAT somados em memoria;
 *   - SPKBFOC: paineis de desvio tau e VAVG nos pontos de analise; XTAU2V (SPK_TAU2VFIX): paineis
 *     de coerencia em velocidade;
 *   - picks (pick_panel do vatools.py, sem os maximos na borda do painel), Vint, modelo VITk+1
 *     (update3d.py), na zona pedida: acima do topo do sal, abaixo da base do sal, ou as duas.
 *     O sal (v >= VSALT_MIN) nunca muda.
 * Depois: migracao com o ultimo modelo (output image) ou o ultimo modelo (output model) sai no fluxo.
 * Em WORK_DIR: vel/VIT0..VITn (ONL), mig/ITk_DN_tau.sgy, _vfix.sgy, _vavg.sgy (mesmos nomes do
 * run_*3d.sh, para o plot_tau.py), e com save_images yes mig/ITk_DN_mig.sgy e FINAL_DN_mig.sgy.
 */

extern "C" {
  void spkbset_( int* nx, int* ny, int* nt, float* apx, int* nnz, int* itzr, float* ddz, float* dt, float* frq1, float* frq2,
                 float* amute, int* nxp, int* nyp, int* nt1, int* nlow, int* nhigh, int* nz, float* zmut, float* hz );
  void spkbv_( float* vdat, int* ntv, int* nxv, int* nyv, float* dzv, int* nxo, int* nyo, int* nz, int* itzr, float* ddz,
               float* dt, int* nt, float* beta, float* vels, float* vrms, int* maxv, float* e, float* x, float* xx );
  void spkbr_( float* d, int* ntd, int* ntr, float* sxh, float* syh, int* igx, int* igy, int* igz, int* ip, float* rp,
               float* vels, float* vrms, float* zmut, float* hz, float* cube, float* wk, float* data, float* tr1, float* yt,
               float* xndx, float* xndx1, float* rr, int* info, int* ifoc, float* tdat );
  void spkbfoc_( float* tdat, float* vels, int* nxout, int* nyout, int* nz, float* dz, int* nt, float* dt, int* jnt,
                 int* ngsnx, int* ngsny, int* iforx, int* ifory, int* irnix, int* irniy, float* vmn, float* vmx,
                 float* otau, float* ovc, float* ovavg, float* zd, float* td, float* s );
  void spkbthr_( int* n );
  void xtau2v_( float* tdata, float* vdata, float* vel, float* vmin, float* vmax, int* nt, float* dt, int* jnt, float* dtr );
}

namespace mod_spk_migvelan {
  enum { OUT_IMAGE = 0, OUT_MODEL = 1 };
  struct VariableStruct {
    // nos
    std::vector<std::string> files;
    std::vector<double> nodeX, nodeY;           // posicao de cada no (1o traco), lida no init
    csTraceHeaderDef* baseHdef;
    // pre-processamento
    double mutsFac, muteVel; float lrm, sampleInt;
    // migracao (SPK_3DBCPMIG)
    int   itype, nx, ny, nnz, itzr, nt, nxout, nyout, threads;
    float dx, dy, ddz, apx, frq1, frq2, amute, gam1, beta, eps, xll, yll, xlr, ylr;
    std::string hdrSx, hdrSy, hdrGx, hdrGy, hdrGz, hdrOff;
    // focalizacao
    int forx, lorx, rnix, fory, lory, riny; float window, vmin, vmax, factor, taudt;
    // atualizacao
    UpdatePar up; int niter;
    // modelo
    int hmt, hmr, ntv, stepx, stepy; float dzv;
    std::vector<float> model;                   // modelo atual, resolucao do arquivo
    std::string workDir;
    bool saveImages; int output;
    // saida
    bool done; int nOut, iOut;
    std::vector<float> outData;                 // tracos de saida (nOut x numSamples)
    int outSamples;
  };
  static void mkdirs( std::string const& d ) { mkdir( d.c_str(), 0755 ); mkdir( (d+"/vel").c_str(), 0755 ); mkdir( (d+"/mig").c_str(), 0755 ); }
  static std::string hms() { time_t t = time(NULL); char b[16]; strftime( b, 16, "%H:%M:%S", localtime(&t) ); return b; }
}
using namespace mod_spk_migvelan;

//------------------------------------------------------------------------------------------------
// Le um CRG: tracos ja com mute e decimados. Devolve "" ou a mensagem de erro.
static std::string readNode( VariableStruct* v, std::string const& fn, std::vector<float>* d, std::vector<float>* sx, std::vector<float>* sy,
                             double* gx, double* gy, double* gz, int* ntOut, float* srOut ) {
  csTraceHeaderDef* def = new csTraceHeaderDef( v->baseHdef );
  csSeismicReader* rd = new csSeismicReader( fn, false, 500 );
  csSuperHeader sh; int bs = 0;
  if( !rd->readFileHeader( &sh, def, &bs, NULL ) ) { delete rd; delete def; return "cannot read file header"; }
  def->resetByteLocation();
  std::string const* hn[] = { &v->hdrSx, &v->hdrSy, &v->hdrGx, &v->hdrGy, &v->hdrGz, &v->hdrOff };
  for( int i = 0; i < 6; i++ ) if( !def->headerExists( *hn[i] ) ) { delete rd; delete def; return "trace header '" + *hn[i] + "' not found"; }
  int idSx = def->headerIndex(v->hdrSx), idSy = def->headerIndex(v->hdrSy), idGx = def->headerIndex(v->hdrGx);
  int idGy = def->headerIndex(v->hdrGy), idGz = def->headerIndex(v->hdrGz), idOff = def->headerIndex(v->hdrOff);
  int nt0 = sh.numSamples; float sr0 = sh.sampleInt;
  int ntr = rd->numTraces();
  // mute (SPK_MUTE): comprimento de saida LRM
  int ntt = ( v->lrm > 0 ) ? (int)( (double)v->lrm/sr0 + 1.1 ) : nt0;
  // decimacao (SPK_RESAMPLE, razao inteira)
  int ratio = 1;
  if( v->sampleInt > 0 && fabs( v->sampleInt - sr0 ) > 1e-4 ) {
    double rr = v->sampleInt/sr0;
    ratio = (int)floor( rr + 0.5 );
    if( fabs( rr - ratio ) > 1e-4 || ratio < 1 ) { delete rd; delete def; return "sample_int must be an integer multiple of the input sample interval"; }
  }
  int ntd = ( ratio > 1 ) ? (int)( (ntt-1)*sr0/v->sampleInt + 1 ) : ntt;
  d->assign( (size_t)ntd*ntr, 0.0f ); sx->assign( ntr, 0.0f ); sy->assign( ntr, 0.0f );
  std::vector<float> s( std::max( nt0, ntt ) + 8 ), w( std::max( nt0, ntt ) + 8 );
  std::vector<char> buf( std::max( bs, def->getTotalNumBytes() ) + 16 );
  csTraceHeader th; th.setHeaders( def );
  for( int k = 0; k < ntr; k++ ) {
    if( !rd->readTrace( &s[0], &buf[0], nt0 ) ) { delete rd; delete def; return "error reading trace"; }
    th.setTraceHeaderValueBlock( &buf[0], def->getTotalNumBytes() );
    if( k == 0 ) { *gx = th.doubleValue(idGx); *gy = th.doubleValue(idGy); *gz = th.doubleValue(idGz); }
    (*sx)[k] = (float)th.doubleValue(idSx); (*sy)[k] = (float)th.doubleValue(idSy);
    if( v->mutsFac > 0 ) {                                               // SPK_MUTE, mute de topo com MUTS
      double t0k = th.doubleValue(idGz)*v->mutsFac, rang = th.doubleValue(idOff);
      double x = t0k*t0k + pow( rang*1000./v->muteVel, 2 );
      int it = std::min( (int)( 1.0 + sqrt(x)/sr0 ), nt0 );
      if( it > 1 ) for( int j = 1; j <= it; j++ ) s[j-1] *= std::max( 0.0f, 1.0f + (float)(j - it)/10.0f );
    }
    for( int j = 0; j < ntt; j++ ) w[j] = ( j < nt0 ) ? s[j] : 0.0f;  // LRM
    float* out = &(*d)[(size_t)k*ntd];
    for( int j = 0; j < ntd; j++ ) { int jj = j*ratio; out[j] = ( jj < ntt ) ? w[jj] : 0.0f; }
  }
  delete rd; delete def;
  *ntOut = ntd; *srOut = ( ratio > 1 ) ? v->sampleInt : sr0;
  return "";
}

//------------------------------------------------------------------------------------------------
// Decimacao do modelo para a grade de saida (como decimateVel do SPK_3DBCPMIG)
static void decimateVel( std::vector<float> const& in, int hmt, int hmr, int ntv, int sx, int sy,
                         std::vector<float>* out, int* hmtO, int* hmrO ) {
  int nx2 = (hmt - 1)/sx + 1, ny2 = (hmr - 1)/sy + 1;
  out->assign( (size_t)nx2*ny2*ntv, 0.0f );
  for( int iy = 0; iy < ny2; iy++ ) for( int ix = 0; ix < nx2; ix++ )
    memcpy( &(*out)[((size_t)iy*nx2 + ix)*ntv], &in[((size_t)(iy*sy)*hmt + ix*sx)*ntv], ntv*sizeof(float) );
  *hmtO = nx2; *hmrO = ny2;
}

//------------------------------------------------------------------------------------------------
// Uma passada: migra todos os nos com o modelo atual. Com focus: TDAT, paineis e (se update) modelo novo.
// Devolve o cubo (nxout*nyout x nzz) em *cube.
static void runPass( VariableStruct* v, csLogWriter* writer, int k, bool focus, std::vector<float>* cube, int* nzzOut ) {
  std::string tag = ( focus ? ( "IT" + std::to_string(k) ) : std::string("FINAL") );
  std::string pref = v->workDir + "/mig/" + tag + "_DN";
  writer->line("  === %s: migracao de %d nos com o modelo VIT%d (%s)", tag.c_str(), (int)v->files.size(), k, hms().c_str());
  // modelo na grade de saida
  std::vector<float> vdat; int hmtd, hmrd;
  decimateVel( v->model, v->hmt, v->hmr, v->ntv, v->stepx, v->stepy, &vdat, &hmtd, &hmrd );
  float dzv = v->dzv; int ntv = v->ntv;

  // primeiro no: amostragem
  std::vector<float> d, sx, sy; double gx = 0, gy = 0, gz = 0; int ntd = 0; float sr = 0;
  std::string err = readNode( v, v->files[0], &d, &sx, &sy, &gx, &gy, &gz, &ntd, &sr );
  if( !err.empty() ) writer->error("No '%s': %s", v->files[0].c_str(), err.c_str());
  int nt = ( v->nt <= 0 || v->nt > ntd ) ? ntd : v->nt;
  float dt = 0.001f*sr;

  int nxp, nyp, nt1, nlow, nhigh, nz;
  std::vector<float> zmut( v->nnz + 10 ), hz( v->nnz + 10 );
  spkbset_( &v->nx, &v->ny, &nt, &v->apx, &v->nnz, &v->itzr, &v->ddz, &dt, &v->frq1, &v->frq2, &v->amute,
            &nxp, &nyp, &nt1, &nlow, &nhigh, &nz, &zmut[0], &hz[0] );
  if( nhigh < nlow ) writer->error("No frequencies between FRQ1 and FRQ2");
  int nxyout = v->nxout*v->nyout, nxy = nxp*nyp, nws = nhigh - nlow + 1;
  int maxv = std::max( 4*nt, 200000 );
  std::vector<float> vels( (size_t)nxyout*(nz+1) ), vrms( maxv + 10 ), e( 2*nt + maxv + 4*nz + 10, 0.0f ), x( v->nnz + nz + 10 ), xx( 2*ntv + 10 );
  spkbv_( &vdat[0], &ntv, &hmtd, &hmrd, &dzv, &v->nxout, &v->nyout, &nz, &v->itzr, &v->ddz, &dt, &nt, &v->beta,
          &vels[0], &vrms[0], &maxv, &e[0], &x[0], &xx[0] );
  int nzz = nz*v->itzr; *nzzOut = nzz;
  cube->assign( (size_t)nxyout*nzz, 0.0f );

  int ifoc[8] = { 0, 0, 1, 1, 1, 1, 1, 0 };
  int jnt = 1, ngsnx = 0, ngsny = 0;
  if( focus ) {
    ngsnx = (v->lorx - v->forx)/v->rnix + 1; ngsny = (v->lory - v->fory)/v->riny + 1;
    jnt = (int)(v->window/sr) + 1;
    if( jnt < 5 ) writer->error("focus_window %g ms too short for sample interval %g ms", v->window, sr);
    ifoc[0] = ngsnx; ifoc[1] = ngsny; ifoc[2] = v->forx; ifoc[3] = v->fory; ifoc[4] = v->rnix; ifoc[5] = v->riny; ifoc[6] = jnt;
  }
  int ngsns = ngsnx*ngsny;
  std::vector<float> tdat( std::max( (size_t)1, (size_t)jnt*ngsns*nz ), 0.0f );

  size_t nxyws = (size_t)nxy*nws;
  size_t id = 1 + 2*(size_t)nxy + 2*nxyws + 3*(size_t)nxy;
  size_t nwk = 2*(id + nxy) + 1 + 4*(size_t)nxy + 2*(size_t)std::max(nxy, nxyout) + 20000;
  int ip[12] = { nxp, nyp, nt, nt1, nlow, nhigh, nz, v->itzr, v->nxout, v->nyout, v->itype, 0 };
  float rp[12] = { v->dx, v->dy, dt, v->ddz, v->apx, v->gam1, v->xll, v->yll, v->xlr, v->ylr, v->eps, 0 };
  int nmig = 0;
  for( size_t inode = 0; inode < v->files.size(); inode++ ) {
    if( inode > 0 ) {
      int ntd2; float sr2;
      err = readNode( v, v->files[inode], &d, &sx, &sy, &gx, &gy, &gz, &ntd2, &sr2 );
      if( !err.empty() ) writer->error("No '%s': %s", v->files[inode].c_str(), err.c_str());
      if( ntd2 != ntd || fabs(sr2 - sr) > 1e-4 ) writer->error("No '%s': %d amostras a %g ms, diferente do primeiro (%d a %g ms)",
                                                                 v->files[inode].c_str(), ntd2, sr2, ntd, sr);
    }
    int nr = (int)sx.size();
    std::vector<float> wk( nwk, 0.0f ), data( (size_t)nxy*v->itzr + 10 ), tr1( 4*std::max(nt, ntd) + 40 ),
                       yt( 20*nt1 + 1000 ), xndx( nxy + 10 ), xndx1( nxy + 10 ), rr( nxy + 10 );
    int igx = (int)lrint(gx), igy = (int)lrint(gy), igz = (int)lrint(gz);
    int info[10] = {0,0,0,0,0,0,0,0,0,0};
    spkbr_( &d[0], &ntd, &nr, &sx[0], &sy[0], &igx, &igy, &igz, ip, rp, &vels[0], &vrms[0], &zmut[0], &hz[0], &(*cube)[0],
            &wk[0], &data[0], &tr1[0], &yt[0], &xndx[0], &xndx1[0], &rr[0], info, ifoc, &tdat[0] );
    if( info[2] == 0 ) { writer->warning("%s: no fora da grade local, ignorado", v->files[inode].c_str()); continue; }
    nmig++;
    writer->line("    %3d/%d  %s  (%d tracos, %d bins vivos)  %s", (int)inode+1, (int)v->files.size(),
                 v->files[inode].substr( v->files[inode].find_last_of('/') + 1 ).c_str(), nr, info[3], hms().c_str());
  }
  writer->line("    %d nos migrados", nmig);
  double r0 = sqrt( (v->xlr-v->xll)*(v->xlr-v->xll) + (v->ylr-v->yll)*(v->ylr-v->yll) );
  double ux = (v->xlr-v->xll)/r0, uy = (v->ylr-v->yll)/r0;
  int sus = (int)lrint( sr*1000.0 );

  if( v->saveImages ) {
    SegyOut fo;
    int nout = v->nnz, susz = (int)lrint( v->ddz*1000.0 );
    if( fo.open( pref + "_mig.sgy", nout, susz, "C 1 SPK_MIGVELAN IMAGE (DEPTH), SAMPLE INTERVAL IN MM" ) ) {
      std::vector<float> xz( nout );
      for( int kk = 1; kk <= v->nyout; kk++ ) for( int i = 1; i <= v->nxout; i++ ) {
        int irec = (kk-1)*v->nxout + i;
        for( int j = 0; j < nout; j++ ) xz[j] = ( j < nzz ) ? (*cube)[(size_t)j*nxyout + irec-1] : 0.0f;
        fo.trace( &xz[0], susz, kk, i, 0, kk, i, v->xll + (i-1)*ux*v->dx - (kk-1)*uy*v->dy, v->yll + (i-1)*uy*v->dx + (kk-1)*ux*v->dy );
      }
      fo.close(); writer->line("    imagem: %s_mig.sgy", pref.c_str());
    }
  }
  if( !focus ) return;

  //--- focalizacao: paineis tau, VAVG, coerencia em velocidade (XTAU2V)
  float dzf = v->itzr*v->ddz;
  int ntz = std::max( nt, nz );
  std::vector<float> otau( (size_t)nt*jnt*ngsns ), ovc( (size_t)nt*jnt*ngsns ), ovavg( (size_t)nt*ngsns );
  std::vector<float> zd( (size_t)nz*jnt + 10 ), td( (size_t)(ntz + nt)*jnt + 10 ), ss( 6*(size_t)(nt + nz) + 1000 );
  spkbfoc_( &tdat[0], &vels[0], &v->nxout, &v->nyout, &nz, &dzf, &nt, &dt, &jnt, &ngsnx, &ngsny, &v->forx, &v->fory,
            &v->rnix, &v->riny, &v->vmin, &v->vmax, &otau[0], &ovc[0], &ovavg[0], &zd[0], &td[0], &ss[0] );
  int iisr = std::max( 1, (int)(8.0f/sr + 0.1f) );
  int mjnt = jnt/2 + 1;
  int ntrd = (jnt-1)/iisr + 1;
  std::vector<float> tauP( (size_t)ngsns*ntrd*nt ), vfix( (size_t)ngsns*ntrd*nt ), keys( ntrd );
  for( int ii = 0; ii < ngsns; ii++ ) {
    for( int j = 1, jt = 0; j <= jnt; j++ ) {
      if( (j-1) % iisr != 0 ) continue;
      memcpy( &tauP[((size_t)ii*ntrd + jt)*nt], &otau[(size_t)ii*nt*jnt + (size_t)(j-1)*nt], nt*sizeof(float) );
      keys[jt] = (float)lrint( (j-mjnt)*sr );
      jt++;
    }
    std::vector<float> tdata( &tauP[(size_t)ii*ntrd*nt], &tauP[(size_t)(ii+1)*ntrd*nt] ), vdata( (size_t)ntrd*nt, 0.0f );
    std::vector<float> vel( &ovavg[(size_t)ii*nt], &ovavg[(size_t)(ii+1)*nt] );
    vdata[0] = v->factor;
    float dtr = ( v->taudt > 0.0f ) ? 0.001f*v->taudt : dt;
    int ntrd2 = ntrd, nt2 = nt;
    xtau2v_( &tdata[0], &vdata[0], &vel[0], &v->vmin, &v->vmax, &nt2, &dt, &ntrd2, &dtr );
    memcpy( &vfix[(size_t)ii*ntrd*nt], &vdata[0], (size_t)ntrd*nt*sizeof(float) );
  }
  {
    SegyOut ft, fv, fa;
    if( ft.open( pref + "_tau.sgy", nt, sus, "C 1 SPK_MIGVELAN TAU DEVIATION  FFID = POINT, OFFSET = TAU [MS]" ) &&
        fv.open( pref + "_vfix.sgy", nt, sus, "C 1 SPK_MIGVELAN VELOCITY COHERENCE (XTAU2V)  FFID = POINT, OFFSET = VELOCITY" ) &&
        fa.open( pref + "_vavg.sgy", nt, sus, "C 1 SPK_MIGVELAN AVERAGE VELOCITY (VAVG), ONE TRACE PER POINT" ) ) {
      float dvv = (v->vmax - v->vmin)/(ntrd - 1);
      for( int iy = 1; iy <= ngsny; iy++ ) for( int ix = 1; ix <= ngsnx; ix++ ) {
        int ii = (iy-1)*ngsnx + ix;
        int dpnx = (ix-1)*v->rnix + v->forx, dpny = (iy-1)*v->riny + v->fory;
        double bx = v->xll + (dpnx-1)*ux*v->dx - (dpny-1)*uy*v->dy, by = v->yll + (dpnx-1)*uy*v->dx + (dpny-1)*ux*v->dy;
        for( int j = 0; j < ntrd; j++ ) {
          ft.trace( &tauP[((size_t)(ii-1)*ntrd + j)*nt], sus, ii, j+1, (int)keys[j], dpny, dpnx, bx, by );
          fv.trace( &vfix[((size_t)(ii-1)*ntrd + j)*nt], sus, ii, j+1, (int)lrint(v->vmin + j*dvv), dpny, dpnx, bx, by );
        }
        fa.trace( &ovavg[(size_t)(ii-1)*nt], sus, ii, 1, 0, dpny, dpnx, bx, by );
      }
      ft.close(); fv.close(); fa.close();
    }
    else writer->warning("Nao consegui gravar os paineis %s_*.sgy", pref.c_str());
  }

  //--- |DT| por ponto (conv3d.py)
  writer->line("    |DT| mediano (ms) e numero de eventos, por ponto (traco, linha de saida):");
  std::vector<double> allDt;
  for( int iy = 0; iy < ngsny; iy++ ) {
    std::string line = "     ";
    for( int ix = 0; ix < ngsnx; ix++ ) {
      int ii = iy*ngsnx + ix;
      float const* P = &tauP[(size_t)ii*ntrd*nt];
      int iw = 0; while( iw < nt && !( ovavg[(size_t)ii*nt + iw] > v->up.vw + 20 ) ) iw++; if( iw == nt ) iw = 0;
      double tw = iw*sr;
      std::vector<Pick> ev = pickPanel( P, ntrd, nt, sr, 0.0, 1.0, tw + 150., v->up.tmax, 0.3, 600., v->up.edge, v->up.valid );
      std::vector<double> dts;
      for( size_t q = 0; q < ev.size(); q++ ) { dts.push_back( fabs( keys[ev[q].j] ) ); allDt.push_back( fabs( keys[ev[q].j] ) ); }
      double med = -1;
      if( !dts.empty() ) { std::sort( dts.begin(), dts.end() ); size_t n = dts.size(); med = ( n % 2 ) ? dts[n/2] : 0.5*(dts[n/2-1]+dts[n/2]); }
      char b[64]; snprintf( b, 64, " %d/%d:%.0f(%d)", (ix)*v->rnix + v->forx, (iy)*v->riny + v->fory, med, (int)dts.size() );
      line += b;
    }
    writer->line( "%s", line.c_str() );
  }
  if( !allDt.empty() ) { std::sort( allDt.begin(), allDt.end() ); writer->line("    |DT| mediano, todos os pontos: %.0f ms", allDt[allDt.size()/2]); }

  //--- atualizacao do modelo
  std::vector<float> Vnew; std::vector<PointReport> rep;
  int nmod = updateModel( v->up, v->model, v->hmt, v->hmr, v->ntv, v->dzv, vfix, ntrd, nt, sr, &Vnew, &rep );
  std::string fnew = v->workDir + "/vel/VIT" + std::to_string(k+1);
  if( !writeOnl( fnew, Vnew, v->hmt, v->hmr, v->ntv, v->dzv ) ) writer->error("Cannot write '%s'", fnew.c_str());
  writer->line("    modelo novo %s: %d colunas atualizadas", fnew.c_str(), nmod);
  for( size_t q = 0; q < rep.size(); q++ ) {
    PointReport const& R = rep[q];
    if( R.far ) { writer->line("     x %d y %d: longe dos nos, sem correcao", R.x, R.y); continue; }
    std::string s;
    for( size_t i = 0; i < R.rows.size(); i++ ) {
      char b[64]; snprintf( b, 64, "  %s%.0f-%.0fm:%.0f", R.rows[i].below ? "b " : "", R.rows[i].z1, R.rows[i].z2, R.rows[i].vint ); s += b;
    }
    char hdr[128];
    if( R.zts < 1e30 ) snprintf( hdr, 128, "x %d y %d (fundo %.0f m, sal %.0f-%s m)", R.x, R.y, R.zwb, R.zts,
                                 R.ztb < 1e30 ? std::to_string((int)R.ztb).c_str() : "fim" );
    else snprintf( hdr, 128, "x %d y %d (fundo %.0f m, sem sal)", R.x, R.y, R.zwb );
    writer->line("     %s:%s", hdr, s.empty() ? " sem picks" : s.c_str());
  }
  v->model.swap( Vnew );
}

//*************************************************************************************************
void init_mod_spk_migvelan_( csParamManager* param, csInitPhaseEnv* env, csLogWriter* writer )
{
  csExecPhaseDef*   edef = env->execPhaseDef;
  csSuperHeader*    shdr = env->superHeader;
  csTraceHeaderDef* hdef = env->headerDef;
  VariableStruct* v = new VariableStruct();
  edef->setVariables( v );
  edef->setExecType( EXEC_TYPE_INPUT );
  edef->setTraceSelectionMode( TRCMODE_FIXED, 1 );
  v->done = false; v->nOut = 0; v->iOut = 0; v->outSamples = 0;
  v->baseHdef = new csTraceHeaderDef( hdef );

  //--- nos
  std::string fn;
  param->getString( "nodes", &fn );
  {
    std::ifstream in( fn.c_str() );
    if( !in ) writer->error("Cannot open node list '%s'", fn.c_str());
    std::string line;
    while( std::getline( in, line ) ) {
      size_t a = line.find_first_not_of(" \t\r"); if( a == std::string::npos || line[a] == '#' ) continue;
      size_t b = line.find_first_of(" \t\r", a);
      v->files.push_back( line.substr( a, b == std::string::npos ? std::string::npos : b - a ) );
    }
  }
  if( v->files.empty() ) writer->error("Node list '%s' is empty", fn.c_str());

  //--- parametros
  v->niter = 1;           if( param->exists("niter") ) param->getInt( "niter", &v->niter );
  v->mutsFac = 0;         if( param->exists("muts_fac") ) param->getDouble( "muts_fac", &v->mutsFac );
  v->muteVel = 1500;      if( param->exists("mute_vel") ) param->getDouble( "mute_vel", &v->muteVel );
  v->lrm = 0;             if( param->exists("lrm") ) param->getFloat( "lrm", &v->lrm );
  v->sampleInt = 0;       if( param->exists("sample_int") ) param->getFloat( "sample_int", &v->sampleInt );
  v->itype = 2; v->nx = 0; v->ny = 0; v->nnz = 0; v->itzr = 5; v->nt = 0; v->nxout = 0; v->nyout = 0; v->threads = 0;
  v->dx = 0; v->dy = 0; v->ddz = 0; v->apx = 0; v->frq1 = 0; v->frq2 = 0; v->amute = 30; v->gam1 = 0; v->beta = 0; v->eps = 0;
  v->xll = 0; v->yll = 0; v->xlr = 100; v->ylr = 0;
  v->hdrSx = "sou_x"; v->hdrSy = "sou_y"; v->hdrGx = "rec_x"; v->hdrGy = "rec_y"; v->hdrGz = "rec_wdep"; v->hdrOff = "offset";
  if( param->exists("itype") ) param->getInt( "itype", &v->itype );
  if( param->exists("nx") )    param->getInt( "nx", &v->nx );
  if( param->exists("ny") )    param->getInt( "ny", &v->ny );
  if( param->exists("dx") )    param->getFloat( "dx", &v->dx );
  if( param->exists("dy") )    param->getFloat( "dy", &v->dy );
  if( param->exists("nnz") )   param->getInt( "nnz", &v->nnz );
  if( param->exists("ddz") )   param->getFloat( "ddz", &v->ddz );
  if( param->exists("itzr") )  param->getInt( "itzr", &v->itzr );
  if( param->exists("nt") )    param->getInt( "nt", &v->nt );
  if( param->exists("apx") )   param->getFloat( "apx", &v->apx );
  if( param->exists("frq1") )  param->getFloat( "frq1", &v->frq1 );
  if( param->exists("frq2") )  param->getFloat( "frq2", &v->frq2 );
  if( param->exists("mute") )  param->getFloat( "mute", &v->amute );
  if( param->exists("elv0") )  param->getFloat( "elv0", &v->gam1 );
  if( param->exists("oty") )   param->getFloat( "oty", &v->beta );
  if( param->exists("eps") )   param->getFloat( "eps", &v->eps );
  if( param->exists("xll") )   param->getFloat( "xll", &v->xll );
  if( param->exists("yll") )   param->getFloat( "yll", &v->yll );
  if( param->exists("xlr") )   param->getFloat( "xlr", &v->xlr );
  if( param->exists("ylr") )   param->getFloat( "ylr", &v->ylr );
  if( param->exists("nxout") ) param->getInt( "nxout", &v->nxout );
  if( param->exists("nyout") ) param->getInt( "nyout", &v->nyout );
  if( param->exists("threads") ) param->getInt( "threads", &v->threads );
  if( param->exists("hdr_shot_x") ) param->getString( "hdr_shot_x", &v->hdrSx );
  if( param->exists("hdr_shot_y") ) param->getString( "hdr_shot_y", &v->hdrSy );
  if( param->exists("hdr_node_x") ) param->getString( "hdr_node_x", &v->hdrGx );
  if( param->exists("hdr_node_y") ) param->getString( "hdr_node_y", &v->hdrGy );
  if( param->exists("hdr_node_z") ) param->getString( "hdr_node_z", &v->hdrGz );
  if( param->exists("hdr_offset") ) param->getString( "hdr_offset", &v->hdrOff );
  if( v->itype != 1 && v->itype != 2 ) writer->error("ITYPE %d not supported: 1 = up-going, 2 = down-going (mirror)", v->itype);
  if( v->apx < 11.0f ) writer->error("APX = %g not supported: multi-velocity PSPI only, APX >= 11", v->apx);
  if( v->nx < 4 || v->ny < 1 ) writer->error("NX and NY (local migration grid) are required");
  if( v->dx <= 0.0f ) writer->error("DX is required");
  if( v->dy == 0.0f ) v->dy = v->dx;
  if( v->nnz <= 0 || v->ddz <= 0.0f ) writer->error("NNZ and DDZ are required");
  if( v->frq2 <= v->frq1 ) writer->error("FRQ2 must be larger than FRQ1");
  if( v->nxout < 1 || v->nyout < 1 ) writer->error("NXOUT and NYOUT (output grid) are required");
  if( v->xll == v->xlr && v->yll == v->ylr ) writer->error("XLL/YLL and XLR/YLR must be different points");

  // focalizacao
  param->getInt( "focus_x", &v->forx, 0 ); param->getInt( "focus_x", &v->lorx, 1 );
  v->rnix = 1; if( param->getNumValues("focus_x") > 2 ) param->getInt( "focus_x", &v->rnix, 2 );
  param->getInt( "focus_y", &v->fory, 0 ); param->getInt( "focus_y", &v->lory, 1 );
  v->riny = 1; if( param->getNumValues("focus_y") > 2 ) param->getInt( "focus_y", &v->riny, 2 );
  if( v->rnix < 1 || v->riny < 1 || v->lorx < v->forx || v->lory < v->fory || v->forx < 1 || v->fory < 1 ||
      v->lorx > v->nxout || v->lory > v->nyout )
    writer->error("focus_x / focus_y: FIRST LAST STEP inside the output grid (%d x %d)", v->nxout, v->nyout);
  v->lorx = v->forx + ((v->lorx - v->forx)/v->rnix)*v->rnix; v->lory = v->fory + ((v->lory - v->fory)/v->riny)*v->riny;
  v->window = 2000; if( param->exists("focus_window") ) param->getFloat( "focus_window", &v->window );
  param->getFloat( "focus_vel", &v->vmin, 0 ); param->getFloat( "focus_vel", &v->vmax, 1 );
  if( v->vmax <= v->vmin || v->vmin <= 0 ) writer->error("focus_vel: 0 < VMIN < VMAX");
  v->factor = 2; if( param->exists("factor") ) param->getFloat( "factor", &v->factor );
  v->taudt = 8;  if( param->exists("tau_dt") ) param->getFloat( "tau_dt", &v->taudt );

  // atualizacao
  UpdatePar& u = v->up;
  u.vw = 1500; u.vsedmax = 4200; u.tmax = 8000; u.tminWb = 300; u.damp = 0.5; u.vsalt = 4000; u.gap = 150;
  u.rmax = 0.05; u.taper = 20; u.maxdist = 0; u.lmed = 3; u.edge = 2; u.valid = 0.8; u.zone = ZONE_ABOVE;
  if( param->exists("vw") )        param->getDouble( "vw", &u.vw );
  if( param->exists("vsedmax") )   param->getDouble( "vsedmax", &u.vsedmax );
  if( param->exists("tmax") )      param->getDouble( "tmax", &u.tmax );
  if( param->exists("tmin_wb") )   param->getDouble( "tmin_wb", &u.tminWb );
  if( param->exists("damp") )      param->getDouble( "damp", &u.damp );
  if( param->exists("vsalt_min") ) param->getDouble( "vsalt_min", &u.vsalt );
  if( param->exists("salt_gap") )  param->getDouble( "salt_gap", &u.gap );
  if( param->exists("rmax") )      param->getDouble( "rmax", &u.rmax );
  if( param->exists("taper") )     param->getDouble( "taper", &u.taper );
  if( param->exists("focus_maxdist") ) param->getDouble( "focus_maxdist", &u.maxdist );
  if( param->exists("lmed") )      param->getInt( "lmed", &u.lmed );
  if( param->exists("pick_edge") ) param->getInt( "pick_edge", &u.edge );
  if( param->exists("pick_valid") ) param->getDouble( "pick_valid", &u.valid );
  if( param->exists("update_zone") ) {
    std::string t; param->getString( "update_zone", &t );
    if( t == "above" ) u.zone = ZONE_ABOVE; else if( t == "below" ) u.zone = ZONE_BELOW; else if( t == "both" ) u.zone = ZONE_BOTH;
    else writer->error("update_zone: above, below or both");
  }
  u.vmin = v->vmin; u.vmax = v->vmax;
  for( int x = v->forx; x <= v->lorx; x += v->rnix ) u.xs.push_back( x );
  for( int y = v->fory; y <= v->lory; y += v->riny ) u.ys.push_back( y );
  u.fxStep = v->rnix; u.fyStep = v->riny;

  // modelo
  param->getString( "vel_file", &fn );
  std::string err = readOnl( fn, &v->hmt, &v->hmr, &v->ntv, &v->dzv, &v->model );
  if( !err.empty() ) writer->error("vel_file '%s': %s", fn.c_str(), err.c_str());
  v->stepx = 1; v->stepy = 1;
  if( param->exists("vel_step_x") ) param->getInt( "vel_step_x", &v->stepx );
  if( param->exists("vel_step_y") ) param->getInt( "vel_step_y", &v->stepy );
  if( v->stepx < 1 || v->stepy < 1 ) writer->error("vel_step_x / vel_step_y must be >= 1");
  u.stepx = v->stepx; u.stepy = v->stepy;

  v->workDir = "WORK3D"; if( param->exists("work_dir") ) param->getString( "work_dir", &v->workDir );
  v->saveImages = false;
  if( param->exists("save_images") ) { std::string t; param->getString( "save_images", &t ); v->saveImages = ( t == "yes" ); }
  v->output = OUT_IMAGE;
  if( param->exists("output") ) {
    std::string t; param->getString( "output", &t );
    if( t == "model" ) v->output = OUT_MODEL; else if( t != "image" ) writer->error("output: image or model");
  }
  mkdirs( v->workDir );

  // posicoes dos nos (para focus_maxdist) e checagem dos cabecalhos
  {
    double r0 = sqrt( (v->xlr-v->xll)*(v->xlr-v->xll) + (v->ylr-v->yll)*(v->ylr-v->yll) );
    double ux = (v->xlr-v->xll)/r0, uy = (v->ylr-v->yll)/r0;
    std::vector<double> ntx, nly;
    for( size_t i = 0; i < v->files.size(); i++ ) {
      csTraceHeaderDef* def = new csTraceHeaderDef( v->baseHdef );
      csSeismicReader* rd = new csSeismicReader( v->files[i], false, 1 );
      csSuperHeader sh; int bs = 0;
      if( !rd->readFileHeader( &sh, def, &bs, NULL ) ) writer->error("Cannot read '%s'", v->files[i].c_str());
      def->resetByteLocation();
      if( !def->headerExists(v->hdrGx) || !def->headerExists(v->hdrGy) ) writer->error("'%s': headers %s/%s not found", v->files[i].c_str(), v->hdrGx.c_str(), v->hdrGy.c_str());
      std::vector<float> s( sh.numSamples + 8 ); std::vector<char> buf( std::max( bs, def->getTotalNumBytes() ) + 16 );
      if( !rd->readTrace( &s[0], &buf[0], sh.numSamples ) ) writer->error("'%s': cannot read the first trace", v->files[i].c_str());
      csTraceHeader th; th.setHeaders( def ); th.setTraceHeaderValueBlock( &buf[0], def->getTotalNumBytes() );
      double x = th.doubleValue( def->headerIndex(v->hdrGx) ), y = th.doubleValue( def->headerIndex(v->hdrGy) );
      v->nodeX.push_back( x ); v->nodeY.push_back( y );
      ntx.push_back( ( (x-v->xll)*ux + (y-v->yll)*uy )/v->dx + 1 ); nly.push_back( ( -(x-v->xll)*uy + (y-v->yll)*ux )/v->dy + 1 );
      writer->line("  No %3d: %s  x %.1f y %.1f  (traco %.1f linha %.1f)  %d tracos x %d amostras a %g ms", (int)i+1, v->files[i].c_str(),
                   x, y, ntx.back(), nly.back(), rd->numTraces(), sh.numSamples, sh.sampleInt);
      if( i == 0 && v->sampleInt > 0 && fabs( v->sampleInt - sh.sampleInt ) > 1e-4 ) {
        double rr = v->sampleInt/sh.sampleInt;
        if( fabs( rr - floor(rr+0.5) ) > 1e-4 ) writer->error("sample_int %g ms is not an integer multiple of %g ms", v->sampleInt, sh.sampleInt);
        if( fabs( rr - 2.0 ) > 1e-4 ) writer->warning("sample_int %g ms = %g x %g ms: decimation without anti-alias filter "
                                                       "(SPK_RESAMPLE method auto would use the spline for a ratio other than 2)", v->sampleInt, rr, sh.sampleInt);
      }
      delete rd; delete def;
    }
    if( u.maxdist > 0 ) {
      for( size_t iy = 0; iy < u.ys.size(); iy++ ) for( size_t ix = 0; ix < u.xs.size(); ix++ ) {
        double m = 1e30;
        for( size_t n = 0; n < ntx.size(); n++ ) m = std::min( m, hypot( (ntx[n]-u.xs[ix])*v->dx, (nly[n]-u.ys[iy])*v->dy ) );
        u.ptDist.push_back( m );
      }
    }
  }

  // modelo inicial em WORK_DIR/vel/VIT0
  if( !writeOnl( v->workDir + "/vel/VIT0", v->model, v->hmt, v->hmr, v->ntv, v->dzv ) ) writer->error("Cannot write '%s/vel/VIT0'", v->workDir.c_str());
  { int nthr = v->threads; spkbthr_( &nthr ); writer->line("  OpenMP threads: %d", nthr); }

  writer->line("  %d nos, NITER %d, modelo %s (%d x %d, %d amostras a %g m, passo %d/%d)", (int)v->files.size(), v->niter, fn.c_str(),
               v->hmt, v->hmr, v->ntv, v->dzv, v->stepx, v->stepy);
  writer->line("  Pontos de analise: tracos %d-%d/%d, linhas %d-%d/%d; janela %g ms; Vavg %g-%g; FACTOR %g; tau_dt %g",
               v->forx, v->lorx, v->rnix, v->fory, v->lory, v->riny, v->window, v->vmin, v->vmax, v->factor, v->taudt);
  writer->line("  Atualizacao: zona %s; VW %g, VSEDMAX %g, VSALT_MIN %g, SALT_GAP %g, TMIN_WB %g, TMAX %g, LMED %d, DAMP %g, RMAX %g, TAPER %g",
               u.zone == ZONE_ABOVE ? "acima do topo do sal" : u.zone == ZONE_BELOW ? "abaixo da base do sal" : "acima e abaixo do sal",
               u.vw, u.vsedmax, u.vsalt, u.gap, u.tminWb, u.tmax, u.lmed, u.damp, u.rmax, u.taper);

  // saida
  if( !hdef->headerExists(HDR_TRCNO.name) ) hdef->addStandardHeader( HDR_TRCNO.name );
  if( !hdef->headerExists(HDR_ROW.name) )   hdef->addStandardHeader( HDR_ROW.name );
  if( !hdef->headerExists(HDR_COL.name) )   hdef->addStandardHeader( HDR_COL.name );
  if( !hdef->headerExists(HDR_BIN_X.name) ) hdef->addStandardHeader( HDR_BIN_X.name );
  if( !hdef->headerExists(HDR_BIN_Y.name) ) hdef->addStandardHeader( HDR_BIN_Y.name );
  if( v->output == OUT_IMAGE ) { shdr->numSamples = v->nnz; shdr->sampleInt = v->ddz; }
  else                         { shdr->numSamples = v->ntv; shdr->sampleInt = v->dzv; }
  shdr->domain = DOMAIN_XD;
  v->outSamples = shdr->numSamples;
}

//*************************************************************************************************
void exec_mod_spk_migvelan_( csTraceGather* traceGather, int* port, int* numTrcToKeep, csExecPhaseEnv* env, csLogWriter* writer )
{
  VariableStruct* v = reinterpret_cast<VariableStruct*>( env->execPhaseDef->variables() );
  csTraceHeaderDef const* hdef = env->headerDef;
  if( !v->done ) {
    std::vector<float> cube; int nzz = 0;
    for( int k = 0; k < v->niter; k++ ) runPass( v, writer, k, true, &cube, &nzz );
    double r0 = sqrt( (v->xlr-v->xll)*(v->xlr-v->xll) + (v->ylr-v->yll)*(v->ylr-v->yll) );
    (void)r0;
    if( v->output == OUT_IMAGE ) {
      runPass( v, writer, v->niter, false, &cube, &nzz );
      int nxyout = v->nxout*v->nyout;
      v->nOut = nxyout;
      v->outData.assign( (size_t)nxyout*v->outSamples, 0.0f );
      for( int irec = 0; irec < nxyout; irec++ )
        for( int j = 0; j < v->outSamples && j < nzz; j++ ) v->outData[(size_t)irec*v->outSamples + j] = cube[(size_t)j*nxyout + irec];
    }
    else {
      if( v->saveImages ) runPass( v, writer, v->niter, false, &cube, &nzz );
      v->nOut = v->hmt*v->hmr;
      v->outData = v->model;
    }
    writer->line("  SPK_MIGVELAN: %d iteracoes, ultimo modelo %s/vel/VIT%d;  saida: %s (%d tracos)  %s", v->niter, v->workDir.c_str(), v->niter,
                 v->output == OUT_IMAGE ? "imagem" : "modelo", v->nOut, hms().c_str());
    v->done = true;
  }
  if( v->iOut >= v->nOut ) { traceGather->freeAllTraces(); return; }
  csTrace* trc = traceGather->trace(0);
  csTraceHeader* th = trc->getTraceHeader();
  int i = v->iOut;
  int ncol = ( v->output == OUT_IMAGE ) ? v->nxout : v->hmt;
  int col = i % ncol + 1, row = i / ncol + 1;
  double ddx = ( v->output == OUT_IMAGE ) ? v->dx : v->dx/v->stepx, ddy = ( v->output == OUT_IMAGE ) ? v->dy : v->dy/v->stepy;
  double r0 = sqrt( (v->xlr-v->xll)*(v->xlr-v->xll) + (v->ylr-v->yll)*(v->ylr-v->yll) );
  double ux = (v->xlr-v->xll)/r0, uy = (v->ylr-v->yll)/r0;
  th->setIntValue( hdef->headerIndex(HDR_TRCNO.name), i+1 );
  th->setIntValue( hdef->headerIndex(HDR_ROW.name), row );
  th->setIntValue( hdef->headerIndex(HDR_COL.name), col );
  th->setDoubleValue( hdef->headerIndex(HDR_BIN_X.name), v->xll + (col-1)*ux*ddx - (row-1)*uy*ddy );
  th->setDoubleValue( hdef->headerIndex(HDR_BIN_Y.name), v->yll + (col-1)*uy*ddx + (row-1)*ux*ddy );
  memcpy( trc->getTraceSamples(), &v->outData[(size_t)i*v->outSamples], v->outSamples*sizeof(float) );
  v->iOut++;
}

//********************************************************************************
void params_mod_spk_migvelan_( csParamDef* pdef ) {
  pdef->setModule( "SPK_MIGVELAN", "Depth-focusing velocity analysis with iterations (SPK_3DBCPMIG + SPK_TAU2VFIX + model update)",
                   "Input module. Reads the node gathers of the list 'nodes' one at a time, applies the mute and the decimation, "
                   "migrates them with SPK_3DBCPMIG's Fortran (velocity focussing at FOCUS_X x FOCUS_Y), maps the tau panels to "
                   "velocity coherence (SPK_TAU2VFIX), picks, computes interval velocities and updates the model above the top of "
                   "salt, below the base of salt, or both; NITER times. Models VIT0..VITn and the panels go to WORK_DIR. "
                   "Output: the image migrated with the last model, or the last model." );
  pdef->addParam( "nodes", "Text file with the node gathers (one .cseis file per line, '#' = comment)", NUM_VALUES_FIXED );
  pdef->addValue( "", VALTYPE_STRING, "File name" );
  pdef->addParam( "niter", "Number of iterations (migration + update)", NUM_VALUES_FIXED );
  pdef->addValue( "1", VALTYPE_NUMBER, "NITER" );
  pdef->addParam( "vel_file", "Initial model: SEISPAK ONL v(z) (as SPK_3DBCPMIG)", NUM_VALUES_FIXED );
  pdef->addValue( "", VALTYPE_STRING, "File name" );
  pdef->addParam( "vel_step_x", "Model DPN per output trace", NUM_VALUES_FIXED );
  pdef->addValue( "1", VALTYPE_NUMBER, "Step" );
  pdef->addParam( "vel_step_y", "Model lines per output line", NUM_VALUES_FIXED );
  pdef->addValue( "1", VALTYPE_NUMBER, "Step" );
  pdef->addParam( "work_dir", "Folder for the models (vel/VITk) and the panels (mig/ITk_DN_*.sgy)", NUM_VALUES_FIXED );
  pdef->addValue( "WORK3D", VALTYPE_STRING, "Folder" );
  pdef->addParam( "output", "Traces given to the flow", NUM_VALUES_FIXED );
  pdef->addValue( "image", VALTYPE_OPTION );
  pdef->addOption( "image", "Image (depth) migrated with the last model" );
  pdef->addOption( "model", "Last velocity model (one trace per model DPN, line by line)" );
  pdef->addParam( "save_images", "Write the image of every iteration (mig/ITk_DN_mig.sgy, FINAL_DN_mig.sgy)", NUM_VALUES_FIXED );
  pdef->addValue( "no", VALTYPE_OPTION );
  pdef->addOption( "no", "No" );
  pdef->addOption( "yes", "Yes" );
  // pre-processamento
  pdef->addParam( "muts_fac", "Mute: T0 [ms] = node depth * MUTS_FAC (as HDR_MATH muts + SPK_MUTE hdr_muts); 0 = no mute", NUM_VALUES_FIXED );
  pdef->addValue( "0", VALTYPE_NUMBER, "MUTS_FAC" );
  pdef->addParam( "mute_vel", "Mute velocity (SPK_MUTE vel)", NUM_VALUES_FIXED );
  pdef->addValue( "1500", VALTYPE_NUMBER, "VEL" );
  pdef->addParam( "lrm", "Output length after the mute [ms] (SPK_MUTE lrm); 0 = input length", NUM_VALUES_FIXED );
  pdef->addValue( "0", VALTYPE_NUMBER, "LRM" );
  pdef->addParam( "sample_int", "Decimate to this sample interval [ms] (integer multiple of the input; SPK_RESAMPLE decimation); 0 = keep", NUM_VALUES_FIXED );
  pdef->addValue( "0", VALTYPE_NUMBER, "ms" );
  pdef->addParam( "hdr_offset", "Offset header for the mute", NUM_VALUES_FIXED );
  pdef->addValue( "offset", VALTYPE_STRING, "Header name" );
  // migracao
  pdef->addParam( "itype", "1 = up-going (direct), 2 = down-going (mirror)", NUM_VALUES_FIXED );
  pdef->addValue( "2", VALTYPE_NUMBER, "ITYPE" );
  pdef->addParam( "apx", "Multi-velocity PSPI (>= 11)", NUM_VALUES_FIXED );
  pdef->addValue( "", VALTYPE_NUMBER, "APX" );
  pdef->addParam( "nx", "Local grid: x bins", NUM_VALUES_FIXED );       pdef->addValue( "", VALTYPE_NUMBER, "NX" );
  pdef->addParam( "ny", "Local grid: y bins", NUM_VALUES_FIXED );       pdef->addValue( "", VALTYPE_NUMBER, "NY" );
  pdef->addParam( "dx", "Bin size x", NUM_VALUES_FIXED );               pdef->addValue( "", VALTYPE_NUMBER, "DX" );
  pdef->addParam( "dy", "Bin size y (default DX)", NUM_VALUES_FIXED );  pdef->addValue( "", VALTYPE_NUMBER, "DY" );
  pdef->addParam( "eps", "Maximum distance for filling an empty bin", NUM_VALUES_FIXED ); pdef->addValue( "0", VALTYPE_NUMBER, "EPS" );
  pdef->addParam( "nnz", "Depth samples", NUM_VALUES_FIXED );           pdef->addValue( "", VALTYPE_NUMBER, "NNZ" );
  pdef->addParam( "ddz", "Depth sample rate", NUM_VALUES_FIXED );       pdef->addValue( "", VALTYPE_NUMBER, "DDZ" );
  pdef->addParam( "itzr", "Depth samples per continuation step", NUM_VALUES_FIXED ); pdef->addValue( "5", VALTYPE_NUMBER, "ITZR" );
  pdef->addParam( "nt", "Time samples used (default: all)", NUM_VALUES_FIXED ); pdef->addValue( "0", VALTYPE_NUMBER, "NT" );
  pdef->addParam( "frq1", "Low frequency [Hz]", NUM_VALUES_FIXED );     pdef->addValue( "", VALTYPE_NUMBER, "FRQ1" );
  pdef->addParam( "frq2", "High frequency [Hz]", NUM_VALUES_FIXED );    pdef->addValue( "", VALTYPE_NUMBER, "FRQ2" );
  pdef->addParam( "mute", "Mute angle [deg]", NUM_VALUES_FIXED );       pdef->addValue( "30", VALTYPE_NUMBER, "MUTE" );
  pdef->addParam( "elv0", "ELV0 (as SPK_3DBCPMIG)", NUM_VALUES_FIXED ); pdef->addValue( "0", VALTYPE_NUMBER, "ELV0" );
  pdef->addParam( "oty", "OTY (as SPK_3DBCPMIG)", NUM_VALUES_FIXED );   pdef->addValue( "0", VALTYPE_NUMBER, "OTY" );
  pdef->addParam( "xll", "Output grid: x of the origin", NUM_VALUES_FIXED ); pdef->addValue( "", VALTYPE_NUMBER, "XLL" );
  pdef->addParam( "yll", "Output grid: y of the origin", NUM_VALUES_FIXED ); pdef->addValue( "", VALTYPE_NUMBER, "YLL" );
  pdef->addParam( "xlr", "Output grid: x of a point along the inline axis", NUM_VALUES_FIXED ); pdef->addValue( "", VALTYPE_NUMBER, "XLR" );
  pdef->addParam( "ylr", "Output grid: y of a point along the inline axis", NUM_VALUES_FIXED ); pdef->addValue( "", VALTYPE_NUMBER, "YLR" );
  pdef->addParam( "nxout", "Output grid: traces in x", NUM_VALUES_FIXED ); pdef->addValue( "", VALTYPE_NUMBER, "NXOUT" );
  pdef->addParam( "nyout", "Output grid: lines in y", NUM_VALUES_FIXED );  pdef->addValue( "", VALTYPE_NUMBER, "NYOUT" );
  pdef->addParam( "hdr_shot_x", "Shot x", NUM_VALUES_FIXED );  pdef->addValue( "sou_x", VALTYPE_STRING, "Header name" );
  pdef->addParam( "hdr_shot_y", "Shot y", NUM_VALUES_FIXED );  pdef->addValue( "sou_y", VALTYPE_STRING, "Header name" );
  pdef->addParam( "hdr_node_x", "Node x (first trace)", NUM_VALUES_FIXED ); pdef->addValue( "rec_x", VALTYPE_STRING, "Header name" );
  pdef->addParam( "hdr_node_y", "Node y", NUM_VALUES_FIXED );  pdef->addValue( "rec_y", VALTYPE_STRING, "Header name" );
  pdef->addParam( "hdr_node_z", "Node depth (migration and mute)", NUM_VALUES_FIXED ); pdef->addValue( "rec_wdep", VALTYPE_STRING, "Header name" );
  pdef->addParam( "threads", "CPU threads (OpenMP); 0 = all", NUM_VALUES_FIXED ); pdef->addValue( "0", VALTYPE_NUMBER, "Threads" );
  // focalizacao
  pdef->addParam( "focus_x", "Analysis points along x, output traces (FIRST LAST STEP)", NUM_VALUES_VARIABLE );
  pdef->addValue( "", VALTYPE_NUMBER, "First" ); pdef->addValue( "", VALTYPE_NUMBER, "Last" ); pdef->addValue( "1", VALTYPE_NUMBER, "Step" );
  pdef->addParam( "focus_y", "Analysis points along y, output lines (FIRST LAST STEP)", NUM_VALUES_VARIABLE );
  pdef->addValue( "", VALTYPE_NUMBER, "First" ); pdef->addValue( "", VALTYPE_NUMBER, "Last" ); pdef->addValue( "1", VALTYPE_NUMBER, "Step" );
  pdef->addParam( "focus_window", "Tau window [ms]", NUM_VALUES_FIXED ); pdef->addValue( "2000", VALTYPE_NUMBER, "ms" );
  pdef->addParam( "focus_vel", "Velocity range of the coherence panels (VMIN VMAX)", NUM_VALUES_FIXED );
  pdef->addValue( "", VALTYPE_NUMBER, "VMIN" ); pdef->addValue( "", VALTYPE_NUMBER, "VMAX" );
  pdef->addParam( "factor", "DTAU = FACTOR*TAU*(1-VC/VM) (SPK_TAU2VFIX)", NUM_VALUES_FIXED ); pdef->addValue( "2", VALTYPE_NUMBER, "FACTOR" );
  pdef->addParam( "tau_dt", "Tau spacing of the panels [ms] (SPK_TAU2VFIX)", NUM_VALUES_FIXED ); pdef->addValue( "8", VALTYPE_NUMBER, "ms" );
  pdef->addParam( "focus_maxdist", "Analysis points farther than this from every node are not used [m]; 0 = all", NUM_VALUES_FIXED );
  pdef->addValue( "0", VALTYPE_NUMBER, "m" );
  pdef->addParam( "pick_edge", "Picks in this many traces at the edge of a panel are ignored", NUM_VALUES_FIXED ); pdef->addValue( "2", VALTYPE_NUMBER, "Traces" );
  pdef->addParam( "pick_valid", "Tau panels (|DT| table): picks at times where less than this fraction of the panel has data are ignored (not used on the velocity panels of the update)", NUM_VALUES_FIXED ); pdef->addValue( "0.8", VALTYPE_NUMBER, "Fraction" );
  // atualizacao
  pdef->addParam( "update_zone", "Where the model is updated (salt v >= VSALT_MIN never changes)", NUM_VALUES_FIXED );
  pdef->addValue( "above", VALTYPE_OPTION );
  pdef->addOption( "above", "Sea floor to top of salt (as update3d.py)" );
  pdef->addOption( "below", "Below the base of salt" );
  pdef->addOption( "both", "Above the top and below the base of salt" );
  pdef->addParam( "vw", "Water velocity", NUM_VALUES_FIXED );               pdef->addValue( "1500", VALTYPE_NUMBER, "m/s" );
  pdef->addParam( "vsedmax", "Maximum interval velocity of sediments", NUM_VALUES_FIXED ); pdef->addValue( "4200", VALTYPE_NUMBER, "m/s" );
  pdef->addParam( "vsalt_min", "Salt = v >= VSALT_MIN", NUM_VALUES_FIXED ); pdef->addValue( "4000", VALTYPE_NUMBER, "m/s" );
  pdef->addParam( "salt_gap", "Picks end SALT_GAP ms above the top of salt and start SALT_GAP ms below its base", NUM_VALUES_FIXED ); pdef->addValue( "150", VALTYPE_NUMBER, "ms" );
  pdef->addParam( "tmin_wb", "Picks start TMIN_WB ms below the sea floor", NUM_VALUES_FIXED ); pdef->addValue( "300", VALTYPE_NUMBER, "ms" );
  pdef->addParam( "tmax", "Picks end at TMAX", NUM_VALUES_FIXED );           pdef->addValue( "8000", VALTYPE_NUMBER, "ms" );
  pdef->addParam( "lmed", "Lateral median LMED x LMED between analysis points (1 = off)", NUM_VALUES_FIXED ); pdef->addValue( "3", VALTYPE_NUMBER, "LMED" );
  pdef->addParam( "damp", "Fraction of the correction applied per iteration", NUM_VALUES_FIXED ); pdef->addValue( "0.5", VALTYPE_NUMBER, "DAMP" );
  pdef->addParam( "rmax", "Maximum correction per iteration (fraction)", NUM_VALUES_FIXED ); pdef->addValue( "0.05", VALTYPE_NUMBER, "RMAX" );
  pdef->addParam( "taper", "Output traces/lines: the correction goes to zero at this distance outside the points", NUM_VALUES_FIXED ); pdef->addValue( "20", VALTYPE_NUMBER, "TAPER" );
}

bool start_exec_mod_spk_migvelan_( csExecPhaseEnv* env, csLogWriter* writer ) { return true; }
void cleanup_mod_spk_migvelan_( csExecPhaseEnv* env, csLogWriter* writer ) {
  VariableStruct* v = reinterpret_cast<VariableStruct*>( env->execPhaseDef->variables() );
  if( v != NULL ) { if( v->baseHdef != NULL ) delete v->baseHdef; delete v; }
}
extern "C" void _params_mod_spk_migvelan_( csParamDef* pdef ) { params_mod_spk_migvelan_( pdef ); }
extern "C" void _init_mod_spk_migvelan_( csParamManager* param, csInitPhaseEnv* env, csLogWriter* writer ) { init_mod_spk_migvelan_( param, env, writer ); }
extern "C" bool _start_exec_mod_spk_migvelan_( csExecPhaseEnv* env, csLogWriter* writer ) { return start_exec_mod_spk_migvelan_( env, writer ); }
extern "C" void _exec_mod_spk_migvelan_( csTraceGather* traceGather, int* port, int* numTrcToKeep, csExecPhaseEnv* env, csLogWriter* writer ) {
  exec_mod_spk_migvelan_( traceGather, port, numTrcToKeep, env, writer );
}
extern "C" void _cleanup_mod_spk_migvelan_( csExecPhaseEnv* env, csLogWriter* writer ) { cleanup_mod_spk_migvelan_( env, writer ); }
