/* jenner-check bundle: exercise the PI_GOR() macro from
   gen_ordinal_gor3.sas against two small hand-built marginal PMFs.

   gen_ordinal_gor3.sas implements the method of Ibrahim & Suliadi (2011)
   for generating correlated discrete ordinal data from a set of marginal
   distributions plus a global-odds-ratio association parameter. PI_GOR
   is the mathematical core of that method: given two marginal PMFs and
   a log-odds-ratio ALPHA, it returns the bivariate joint cell
   probabilities implied by the specified association. The repo ships no
   direct caller for it -- it's %include'd by the two sim_genord_gor3_d4
   drivers (via the higher-level JOINT_PI wrapper), which build a
   4-time-point x 9-parameter marginal matrix from a fitted
   proportional-odds model and simulate 5000 replicates per scenario.
   This bundle keeps the real call shape (PI_GOR on two marginal PMF
   vectors with a log-odds-ratio ALPHA) but shrinks it to a single pair
   of 3-category marginals (K=3, matching the sim drivers' K=3 design).

   The PI_GOR definition below (proc iml ... finish pi_gor;) is copied
   byte-for-byte from this repo's gen_ordinal_gor3.sas -- the runner
   uploads only autoexec.sas + script.sas, so it's inlined here rather
   than %include'd from a sibling file that would never reach the API.
   The call runs in the SAME PROC IML block as the definition (rather
   than the repo's own store module=_all_; / a later, separate proc iml;
   load module=_all_; -- functionally the same for exercising PI_GOR()
   itself; the two-step form is a known, already-tracked Jenner gap).
   The original file's own "OPTIONS NODATE NOCENTER PS=1000;" line (a
   cosmetic display option, not needed for correctness) is commented out
   below for the same reason -- OPTIONS mid-PROC-IML is a second,
   separately-tracked gap.

   This bundle calls PI_GOR directly rather than the file's higher-level
   JOINT_PI wrapper: JOINT_PI's only path to a result runs through this
   file's own linprog helper (CALL LINPROG -> CALL LP with an omitted
   optional argument), which is a third, separately-tracked gap -- that
   construct fails to PARSE on Jenner, so linprog's source can't even be
   inlined here without breaking the whole bundle, whether or not it's
   ever called. PI_GOR has no dependency on linprog and is the
   mathematical core of the association method, so it's the honest way
   to exercise this file's real logic without tripping that gap. */

/*SAS macro for generating correlated discrete ordinal data
SEE: Ibrahim NA et al.(2011)*/
/* modification by Yukio Tada on 11Feb2021 */

/******************************************/
/*Ver2: To assume AR(1) as covariance structure*/
/******************************************/

/* NOTE: THE linprog MODUL IS TAKEN FROM SAS HELP*/
PROC IML;
/* OPTIONS NODATE NOCENTER PS=1000; -- this repo's original cosmetic
   display options (page size / date suppression) are commented out for
   this bundle: they don't affect JOINT_PI's numeric results. */

START PI_GOR(PI1,PI2,ALPHA,RESULT);
PSI=EXP(ALPHA);

P1 = cusum(PI1);
P2 = cusum(PI2);

Nc=NROW(P1);
S_ijk=J(Nc,Nc,0);
F_ijk=J(Nc,Nc,0);
PP_ijk=J(Nc,Nc,0);
DO L=1 to Nc;
DO M=1 to Nc;
S_ijk[L,M]=SQRT((1+(P1[L,1]+P2[M,1])*(PSI-1))**2+4*PSI*(1-PSI)*P1[L,1]*P2[M,1]);
IF PSI^=1 THEN F_ijk[L,M]=(1+(P1[L,1]+P2[M,1])*(PSI-1)-S_ijk[L,M])/(2*(PSI-1));
ELSE F_ijk[L,M]=P1[L,1]*P2[M,1];
     if L=1 & M=1 then PP_ijk[L,M]=F_ijk[L,M];
else if L=1 & M>1 then PP_ijk[L,M]=F_ijk[L,M]-F_ijk[L,M-1];
else if L>1 & M=1 then PP_ijk[L,M]=F_ijk[L,M]-F_ijk[L-1,M];
else if L>1 & M>1 then PP_ijk[L,M]=F_ijk[L,M]-F_ijk[L,M-1]-F_ijk[L-1,M]+F_ijk[L-1,M-1];
END;
END;
RESULT=PP_ijk;
FINISH PI_GOR;


/* linprog and JOINT_PI (which depends on it) are intentionally omitted
   from this bundle -- see the header comment above. */

/* ---- caller: exercise PI_GOR() on two small mock marginal PMFs ---- */

  /* Two 3-category marginal PMFs (K=3, matching the sim drivers' K=3
     design), each summing to 1. PI_GOR cumulates them internally. */
  pi1 = {0.3, 0.4, 0.3};
  pi2 = {0.2, 0.5, 0.3};

  alpha = 0.5;   /* log(global odds ratio) / 2, same scaling the sim drivers use */

  call pi_gor(pi1, pi2, alpha, joint_probs);

  print "bivariate joint cell probabilities (rows=time1 cats, cols=time2 cats)";
  print joint_probs;
  print "row sums should reproduce the cumulative pi1 (sanity check)";
  print (joint_probs[,+]);

  quit;
