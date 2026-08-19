/* jenner-check bundle t001_numvar_getdata
 *
 * Source: HM1.SAS (Wittelab/glimmix) — the %numvar and %getdata utility
 * macros used by the repo's hierarchical-modeling pipeline (HMMACRO.SAS)
 * to build fixed-format "input" variable lists (X1 X2 ... X12) and read
 * the first-/second-stage design matrices off disk.
 *
 * %numvar is reproduced verbatim (it is pure macro text, no I/O).
 *
 * %getdata in the original reads "&dir&filename" from a physical path via
 * a literal-quoted infile statement, which has no self-contained analog in
 * a hosted-run bundle. Here it is adapted to read from a `filename ...
 * temp;` fileref that this script populates first with a small sample
 * mirroring X_DAT's real shape (12 numeric design-matrix columns), so the
 * macro's own input-list construction and row-reading logic still runs
 * unmodified against real column counts from the repo (nvarX=12, as used
 * by HM1.SAS's %getXZ call).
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

/* small sample mirroring X_DAT's real shape: 12-column first-stage
   design matrix, five subjects (X_DAT itself ships 130 rows x 12 cols) */
filename xsamp temp;
data _null_;
  file xsamp;
  put "1.105 0 0.91 0.24375 0.91 0 0.24375 0.475 0 0 0 0";
  put "1.6575 0 0.91 0.91 0 0 0.91 3.205 0 0 0 0.78";
  put "0.455 0.455 1.365 0.455 0 1.365 0.455 1.82 0.6825 0 0 0.56875";
  put "0.91 0.91 1.365 0.91 0 1.365 0 1.365 0.26 0 0 0.78";
  put "3.4 3.4 1.105 0 1.105 1.105 0 4.565 0 0 0 1.0725";
run;

%getdata(dirr=xsamp, filename=X_dat, typedata=X, nvar=12);

proc print data=X_datx;
run;

proc contents data=X_datx varnum;
run;
