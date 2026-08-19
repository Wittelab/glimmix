/* jenner-check bundle t002_getxz_matrix
 *
 * Source: HM1.SAS (Wittelab/glimmix) — %numvar, %getdata and %getXZ, the
 * repo's macros for assembling the "hierarchical modeling" analysis
 * dataset described in Witte et al. 2000 (Epidemiology 11:684-688): a
 * first-stage subject-level design matrix X, a second-stage locus-level
 * design matrix Z, and the matrix product X*Z (computed in PROC IML) that
 * becomes the random-effect covariates merged with the outcome Y and
 * confounders W. This also exercises the %if %upcase(&semi=YES) branch,
 * which reads the prior variance vector (tau) and reshapes it into a
 * diagonal (row=col=_n_) covariance-prior dataset for the semi-Bayes
 * second stage.
 *
 * %numvar and %getXZ are reproduced verbatim. %getdata's infile target is
 * adapted from a literal quoted disk path to filename-temp filerefs
 * populated with small samples that mirror the real files' shapes
 * (X_DAT/Y_DAT/W_DAT are subject-indexed, 130 rows; Z_DAT/TAU_DAT are
 * locus-indexed, 12 rows) — here scaled down to 5 subjects x 4 loci so
 * the bundle stays small while keeping X (5x4) and Z (4x3) conformable
 * for X*Z, exactly as the macro requires. %getXZ's own calls to %getdata
 * pass dirr=&dir, but %dir is never set by the repo's HMMACRO.SAS caller
 * (it stays blank) and %getdata's dirr parameter is not referenced inside
 * %getdata's body at all in the original — a latent unused-parameter bug
 * in the repo's own code. Here dirr= is instead pointed at each dataset's
 * own fileref so the macro can resolve a path in a bundle with no disk.
 */

%macro numvar(number,tdata);
  %local i;
  %do i = 1 %to &number;
    &tdata&i
  %end;
%mend numvar;

%macro getdata(dirr, filename, typedata, nvar);
  data &filename.x;
  infile &dirr;
  input %numvar(&nvar, &typedata);
  code = _n_;
  run;
%mend getdata;

%macro getXZ(dir=, Ydata=, Wdata=, Xdata=, Zdata=,
            taudata=, nvarX=, nvarZ=, nvarW=,
            semi=, cov=);

  %let nvarY = 1;
  %getdata(dirr=&Ydata, filename=&Ydata, typedata=Y, nvar=&nvarY);
  %if %upcase(&cov)=YES %then
      %getdata(dirr=&Wdata, filename=&Wdata, typedata=W, nvar=&nvarW);
  %getdata(dirr=&Xdata, filename=&Xdata, typedata=X, nvar=&nvarX);
  %getdata(dirr=&Zdata, filename=&Zdata, typedata=Z, nvar=&nvarZ);

  proc iml;
    use &Xdata.x;
    read all var { %numvar(&nvarX, X) } into X;
    use &Zdata.x;
    read all var { %numvar(&nvarZ, Z) } into Z;

    XZ = X*Z;

    create XZdata from XZ;
    append from XZ;
  quit;

  data XZdata;
    set XZdata;
    code=_n_;
  run;

  data dataset;
    %if %upcase(&cov=YES) %then
      %do;
      merge &Ydata.x &Wdata.x &Xdata.x XZdata;
      by code;
      %end;
    %else
      %do;
      merge &Ydata.x &Xdata.x XZdata;
      by code;
      %end;
  run;


  %if %upcase(&semi=YES) %then
    %do;
      data tau2;
        infile &taudata;
        input value;
        keep row col value;
        row = _n_;
        col = _n_;
      run;
    %end;

%mend getXZ;

/* small samples mirroring the real X_DAT/Y_DAT/W_DAT (subject-indexed)
   and Z_DAT/TAU_DAT (locus-indexed) shapes: 5 subjects, 4 loci */
filename ysamp temp;
data _null_;
  file ysamp;
  put "1"; put "1"; put "0"; put "1"; put "0";
run;

filename wsamp temp;
data _null_;
  file wsamp;
  put "1564.0 23.95";
  put "2152.6 32.04";
  put "1536.0 28.48";
  put "2559.6 26.40";
  put "1625.7 29.72";
run;

filename xsamp temp;
data _null_;
  file xsamp;
  put "1.105 0 0.91 0.24375";
  put "1.6575 0 0.91 0.91";
  put "0.455 0.455 1.365 0.455";
  put "0.91 0.91 1.365 0.91";
  put "3.4 3.4 1.105 0";
run;

filename zsamp temp;
data _null_;
  file zsamp;
  put "48000 0 8";
  put "74000 1 1300";
  put "192000 6 480";
  put "66000 0.74 31.79";
run;

filename tausamp temp;
data _null_;
  file tausamp;
  put "0.1250659";
  put "0.1250659";
  put "0.1250659";
  put "0.1250659";
run;

%getXZ(dir=,
       Ydata=ysamp,
       Wdata=wsamp,
       Xdata=xsamp,
       Zdata=zsamp,
       taudata=tausamp,
       nvarX=4, nvarZ=3, nvarW=2,
       semi=YES,
       cov=YES);

proc print data=dataset;
run;

proc print data=tau2;
run;
