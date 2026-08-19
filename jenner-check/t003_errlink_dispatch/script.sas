/* jenner-check bundle t003_errlink_dispatch
 *
 * Source: glimmix.sas (Wittelab/glimmix) — the %errlink macro, the
 * error-distribution / link-function dispatch table at the mathematical
 * core of the %glimmix macro (fits generalized linear mixed models via
 * iteratively reweighted PROC MIXED calls, per Wolfinger & O'Connell
 * 1993). Given &error (BINOMIAL/POISSON/NORMAL/GAMMA/INVGAUSSIAN/USER),
 * it resolves the variance function, deviance function, and the link's
 * eta/deta/mu/dmu formulas that %init and %mixed later splice into the
 * working-response DATA step for each IRLS iteration.
 *
 * Reproduced verbatim from glimmix.sas. HMMACRO.SAS's own driver call
 * uses error=binomial (the default link resolves to LOGIT), which is
 * exercised first below; POISSON is exercised second to show the same
 * dispatcher resolving a different family/link pair, since the full
 * %glimmix macro itself is too compute-heavy to fit the hosted API's
 * execution window (it runs PROC MIXED at least 3 times per call — see
 * meta.json) but %errlink is pure macro-variable logic, no PROC calls,
 * so it runs standalone.
 */

%macro errlink;

 /*---error distributions: set variance and deviance functions---*/
 %let exiterr = 0;
 %if %length(&error)=0 %then %do;
    %if %length(&errvar) and %length(&errdev) %then %let error=USER;
    %else %let error=BINOMIAL;
 %end;
 %if %length(&linkn) and %length(&link)=0 %then %let link=NLIN;
 %if %length(&linku) and %length(&link)=0 %then %let link=USER;
 %if &error=BINOMIAL or &error=B %then %do;
    %let errorfn=BINOMIAL;
    %let varform=mu*(1-mu);
    %let devform=_wght*2*(_y*log(_y/mu) + (1-_y)*log((1-_y)/(1-mu)));
    %if %length(&link)=0 %then %let link=LOGIT;
 %end;
 %else %if &error=POISSON or &error=P %then %do;
    %let errorfn=POISSON;
    %let varform=mu;
    %let devform=_wght*2*_y*log(_y/mu);
    %if %length(&link)=0 %then %let link=LOG;
 %end;
 %else %if &error=NORMAL or &error=N %then %do;
    %let errorfn=NORMAL;
    %let varform=1;
    %let devform=_wght*(_y-mu)**2;
    %if %length(&link)=0 %then %let link=IDENTITY;
 %end;
 %else %if &error=GAMMA or &error=G %then %do;
    %let errorfn=GAMMA;
    %let varform=mu**2;
    %let devform=_wght*-2*log(_y/mu);
    %if %length(&link)=0 %then %let link=RECIPROCAL;
 %end;
 %else %if &error=INVGAUSSIAN or &error=IG %then %do;
    %let errorfn=INVGAUSSIAN;
    %let varform=mu**3;
    %let devform=_wght*(((_y-mu)**2)/(_y*mu*mu));
    %if %length(&link)=0 %then %let link=INVGAUSSIAN;
 %end;
 %else %if &error=USER or &error=U %then %do;
    %let errorfn=USER;
    %if %length(&errvar) %then %let varform=&errvar;
    %else %let exiterr = 1;
    %if %length(&errdev) %then %let devform=&errdev;
    %else %let exiterr = 1;
    %if %length(&link)=0 %then %let link=LOGIT;
 %end;

 /*---truncate link function, so we can match if a power link---*/
 %if %length(&link)>5 %then %let trlink=%substr(&link,1,5);
 %else %let trlink=&link;

 /*---link functions; set eta, mu, and derivative formulas---*/
 %if &trlink=LOGIT %then %do;
    %let linkfn=LOGIT;
    %let etaform=log(mu/(1-mu));
    %let detaform=1/(mu*(1-mu));
    %let muform=exp(eta)/(1+exp(eta));
    %let dmuform=exp(eta)/(1+exp(eta))**2;
 %end;
 %else %if &trlink=PROBI %then %do;
    %let linkfn=PROBIT;
    %let etaform=probit(mu);
    %let detaform=(probit(mu+&numder)-probit(mu-&numder))/
       (2*&numder);
    %let muform=probnorm(eta);
    %let dmuform=(probnorm(eta+&numder)-probnorm(eta-&numder))/
       (2*&numder);
 %end;
 %else %if &trlink=CLOGL %then %do;
    %let linkfn=COMPLEMENTARY LOG LOG;
    %let etaform=log(-log(1-mu));
    %let detaform=-1/((1-mu)*log(1-mu));
    %let muform=1-exp(-exp(eta));
    %let dmuform=exp(-exp(eta))*exp(eta);
 %end;
 %else %if &trlink=LOGLO %then %do;
    %let linkfn=LOG LOG;
    %let etaform=-log(-log(mu));
    %let detaform=-1/(mu*log(mu));
    %let muform=exp(-exp(-eta));
    %let dmuform=exp(-exp(-eta))*exp(-eta);
 %end;
 %else %if &trlink=IDENT %then %do;
    %let linkfn=IDENTITY;
    %let etaform=mu;
    %let detaform=1;
    %let muform=eta;
    %let dmuform=1;
 %end;
 %else %if &trlink=LOG %then %do;
    %let linkfn=LOG;
    %let etaform=log(mu);
    %let detaform=1/mu;
    %let muform=exp(eta);
    %let dmuform=exp(eta);
 %end;
 %else %if &trlink=EXP %then %do;
    %let linkfn=EXPONENTIAL;
    %let etaform=exp(mu);
    %let detaform=exp(mu);
    %let muform=log(eta);
    %let dmuform=1/eta;
 %end;
 %else %if &trlink=RECIP %then %do;
    %let linkfn=INVERSE;
    %let etaform=1/mu;
    %let detaform=-1/mu**2;
    %let muform=1/eta;
    %let dmuform=-1/eta**2;
 %end;
 %else %if &trlink=POWER %then %do;
    %let linklen = %eval(%length(&link)-7);
    %let expon=%substr(&link,7,&linklen);
    %let linkfn=POWER(&expon);
    %let etaform=mu**(&expon);
    %let detaform=(&expon)*mu**(&expon-1);
    %let muform=eta**(1/(&expon));
    %let dmuform=(1/(&expon))*eta**(1/(&expon)-1);
 %end;
 %else %if &trlink=INVGA %then %do;
    %let linkfn=POWER(-2);
    %let etaform=mu**(-2);
    %let detaform=-2*mu**(-3);
    %let muform=eta**(-1/2);
    %let dmuform=(-1/2)*eta**(-3/2);
 %end;
 %else %if &trlink=BOXCO %then %do;
    %let linkfn=BOX-COX;
    %let linklen = %eval(%length(&link)-8);
    %let expon=%substr(&link,8,&linklen);
    %let etaform=(mu**(&expon)-1)/(&expon);
    %let detaform=mu**((&expon)-1);
    %let muform=((&expon)*eta + 1)**(1/(&expon));
    %let dmuform=((&expon)*eta + 1)**(1/(&expon)-1);
 %end;
 %else %if &trlink=USER %then %do;
    %let linkfn=USER;
    %if %length(&linku) %then %let etaform=&linku;
    %else %let exiterr = 1;
    %if %length(&linkud) %then  %let detaform=&linkud;
    %else %let exiterr = 1;
    %if %length(&linkui) %then %let muform=&linkui;
    %else %let exiterr = 1;
    %if %length(&linkuid) %then %let dmuform=&linkuid;
    %else %let exiterr = 1;
 %end;
 %else %if &trlink=NLIN %then %do;
    %let linkfn=NONLINEAR;
    %if %length(&linkn) %then %let nlinform=&linkn;
    %else %let exiterr = 1;
    %if %length(&linknd) %then %let nlinder=&linknd;
    %else %let exiterr = 1;
 %end;

 %put options = &options;
 %put intopt = &intopt;
 %put varlst = &varlst;
 %put error = &errorfn;
 %put variance = &varform;
 %put deviance = &devform;
 %put link:  eta = &etaform;
 %put dlink:  deta = &detaform;
 %put invlink:  mu = &muform;

%mend errlink;

/* HMMACRO.SAS's driver call uses error=binomial (the repo's actual
   analysis is a binomial hierarchical model per Witte et al. 2000) —
   the default link resolves to LOGIT. &intopt and &varlst are normally
   set by %init earlier in the real %glimmix orchestration; declared
   empty here since this bundle calls %errlink standalone. */
%let error = BINOMIAL;
%let link = ;
%let linkn = ;
%let linku = ;
%let numder = 1e-5;
%let options = ;
%let intopt = ;
%let varlst = ;
%errlink

data _null_;
  put "BINOMIAL/LOGIT resolved formulas:";
  put "  errorfn  = &errorfn";
  put "  variance = &varform";
  put "  eta(mu)  = &etaform";
  put "  mu(eta)  = &muform";
run;

/* second family, to show the same dispatcher resolving a different
   error/link pair (not used by this repo's own driver, but the same
   macro logic exercised on a second branch) */
%let error = POISSON;
%let link = ;
%errlink

data _null_;
  put "POISSON/LOG resolved formulas:";
  put "  errorfn  = &errorfn";
  put "  variance = &varform";
  put "  eta(mu)  = &etaform";
  put "  mu(eta)  = &muform";
run;
