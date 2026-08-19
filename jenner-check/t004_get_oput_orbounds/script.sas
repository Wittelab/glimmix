/* jenner-check bundle t004_get_oput_orbounds
 *
 * Source: HM1.SAS (Wittelab/glimmix) — the %get_oput macro, the
 * post-estimation step of the repo's hierarchical-modeling pipeline
 * (Witte et al. 2000, Epidemiology 11:684-688). It slices the mixed
 * model equations solution (mmeqsol) that %glimmix's PROC MIXED
 * produces into the second-stage covariate block (pi) and the
 * subject-level random-effect block (delta), reconstructs the combined
 * covariance matrix, back-transforms the first-stage estimates to odds
 * ratios (orb = exp(b)) with 95% confidence bounds, and reports the
 * second-stage covariate estimates (pi) and their standard errors.
 *
 * %numvar and %get_oput reproduced verbatim. mmeqsol is normally the
 * PROC MIXED solution %glimmix produces at the end of its iterative fit
 * (see t003_errlink_dispatch/meta.json for why the full %glimmix run
 * itself does not fit the hosted API's execution window); here a small
 * symmetric positive-definite mock mmeqsol (10x11: 10 parameter rows +
 * 1 solution column) stands in, scaled down from the repo's real
 * nvarW=6/nvarZ=8/nvarX=12 call to nvarW=2/nvarZ=3/nvarX=4 so the block
 * indexing (p1/p2 for pi, d1/d2 for delta) still follows %get_oput's own
 * formulas exactly. X and Z are the same kind of small design-matrix
 * samples used in t002_getxz_matrix, resized to 4 and 3 columns to match.
 */

%macro numvar(number,tdata);
  %local i;
  %do i = 1 %to &number;
    &tdata&i
  %end;
%mend numvar;

%macro get_oput(dir=, Xdata=, Zdata=,
                nvarX=, nvarZ=, nvarW=, nmsol=);
  proc iml;
    use mmeqsol;
    read all var { %numvar(&nmsol, col) } into mmeqsol;

    p1 = &nvarW + 2;
    p2 = &nvarZ + &nvarW + 1;
    d1 = &nvarZ + p1;
    d2 = &nvarZ + &nvarW + &nvarX + 1;

    varpi = mmeqsol[p1:p2, p1:p2];
    varD = mmeqsol[d1:d2, d1:d2];
    cov_pd = mmeqsol[p1:p2, d1:d2];
    pi = mmeqsol[p1:p2, &nmsol];
    delta = mmeqsol[d1:d2, &nmsol];

    use &Xdata.x;
    read all var { %numvar(&nvarX, X) } into X;
    use &Zdata.x;
    read all var { %numvar(&nvarZ, Z) } into Z;

    b=Z*pi + delta; /* calculating the estimates for beta  */
    orb=exp(b);

    varb=Z*varpi*t(Z) + vard + Z*cov_pd + t(cov_pd)*t(Z);
    /* covariance matrix of t */

    stderr=vecdiag(varb);

    do i=1 to nrow(varb);
    if stderr[i]<0 then stderr[i]=0;
    end;
    stderr=sqrt(stderr);
    lower=b-1.96*stderr; /* upper and lower confidence bounds of beta */
    upper=b+1.96*stderr;

    orb=exp(b); /* first stage odds ratio */
    orupper=exp(upper); /* upper and lower confidence bounds of odds ratio */
    orlower=exp(lower);

    varpi=vecdiag(varpi);
    /* variances of the second stage covariate estimates */
    stdpi=sqrt(varpi);

    x = t("X1":"X&nvarX");
    z = t("Z1":"Z&nvarZ");
    print x b stderr, x orb orlower orupper,
    z pi stdpi;
  quit;

%mend get_oput;

/* mock mmeqsol: 10 parameter rows x (10 covariance cols + 1 solution
   col) — a small symmetric positive-definite stand-in for the PROC
   MIXED mixed-model-equations solution %glimmix would otherwise
   produce, sized so %get_oput's own p1/p2/d1/d2 block formulas (with
   nvarW=2, nvarZ=3, nvarX=4) slice out a 3-row pi block and a 4-row
   delta block exactly as they would from the real 27x28 solution. */
data mmeqsol;
  input col1-col10 col11;
  datalines;
1.0789 -0.0475 -0.0225 -0.0277 0.0236 0.0177 0.0392 -0.0413 -0.0078 -0.047 1.104
-0.0475 0.7983 0.0005 -0.0473 -0.0301 0.015 0.0045 -0.028 0.0089 0.0309 -1.0838
-0.0225 0.0005 1.0912 0.0306 0.0198 -0.016 -0.0345 0.0457 -0.0163 -0.0407 -1.8716
-0.0277 -0.0473 0.0306 0.837 0.0347 0.0104 0.0307 0.023 0.0036 0.0473 -0.7382
0.0236 -0.0301 0.0198 0.0347 0.8918 0.0052 0.0329 0.0119 0.0362 0.0077 -0.929
0.0177 0.015 -0.016 0.0104 0.0052 1.1948 -0.0454 -0.0272 -0.0211 -0.042 -1.1561
0.0392 0.0045 -0.0345 0.0307 0.0329 -0.0454 1.0829 -0.0399 -0.0222 0.0136 1.7716
-0.0413 -0.028 0.0457 0.023 0.0119 -0.0272 -0.0399 1.0375 -0.013 -0.029 1.5055
-0.0078 0.0089 -0.0163 0.0036 0.0362 -0.0211 -0.0222 -0.013 1.0151 0.0437 -0.7413
-0.047 0.0309 -0.0407 0.0473 0.0077 -0.042 0.0136 -0.029 0.0437 1.2233 0.6218
;
run;

/* small samples mirroring X_DAT/Z_DAT shapes, resized to nvarX=4,
   nvarZ=3 to match the mock mmeqsol above. Z is scaled down from
   Z_DAT's raw magnitude (column 1 runs into the tens of thousands in
   the real file) since combined with the mock mmeqsol's pi block it
   would otherwise send exp(b) to overflow -- the point of this bundle
   is to demonstrate %get_oput's odds-ratio back-transform on sane
   numbers, not to reproduce Z_DAT's real units. */
data xsampx;
  input X1-X4;
  code = _n_;
  datalines;
1.105 0 0.91 0.24375
1.6575 0 0.91 0.91
0.455 0.455 1.365 0.455
0.91 0.91 1.365 0.91
3.4 3.4 1.105 0
;
run;

data zsampx;
  input Z1-Z3;
  code = _n_;
  datalines;
0.48 0 0.08
0.74 1 0.13
1.92 0.6 0.48
0.66 0.74 0.32
;
run;

%get_oput(dir=,
          Xdata=xsamp,
          Zdata=zsamp,
          nvarX=4, nvarZ=3, nvarW=2, nmsol=11);
