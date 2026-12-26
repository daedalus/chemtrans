------------------------- MODULE MCRetrosynthesis -------------------------
(***************************************************************************)
(* A finite instance of Retrosynthesis for the TLC model checker.           *)
(*                                                                          *)
(* The rule set is chosen to exercise the cases the search loop has to get  *)
(* right, rather than to be chemically meaningful:                          *)
(*                                                                          *)
(*   t_split   m1 -> m3 + m4   a disconnection into two fragments, both of  *)
(*                             which are starting materials                 *)
(*   t_chain   m1 -> m2        a one-fragment step onto an unresolved       *)
(*                             molecule, which must then be resolved too    *)
(*   t_finish  m2 -> m3        resolves it                                  *)
(*   t_cycle   m2 -> m1        a cycle, m1 -> m2 -> m1, so termination      *)
(*                             rests on the depth bound and node budget     *)
(*   t_dup     m1 -> m2 + m2   the same molecule twice on the frontier,     *)
(*                             which the multiset visited key must keep     *)
(*   t_noop    m2 -> m2        the self-edge the implementation skips       *)
(*   t_dead    m1 -> m5        a precursor nothing can resolve              *)
(*                                                                          *)
(* and three that exercise multi-molecule reverse rules:                    *)
(*                                                                          *)
(*   t_pair    2 m2 -> m3      two equivalents of one molecule, reachable   *)
(*                             from a frontier holding a single copy        *)
(*   t_mixed   m1 + m2 -> m4   two distinct molecules, so both must be on   *)
(*                             the frontier before it can fire              *)
(*   t_wide    m1+m2+m3+m4     arity 4, above MaxArity, never tried         *)
(***************************************************************************)
EXTENDS Naturals, Sequences, FiniteSets

CONSTANTS m1, m2, m3, m4, m5

MCMol       == {m1, m2, m3, m4, m5}
MCTarget    == m1
MCAvailable == {m3, m4}

MCReverse ==
    { [rev |-> "t_split",  consumes |-> <<m1>>,     precursors |-> <<m3, m4>>],
      [rev |-> "t_chain",  consumes |-> <<m1>>,     precursors |-> <<m2>>],
      [rev |-> "t_finish", consumes |-> <<m2>>,     precursors |-> <<m3>>],
      [rev |-> "t_cycle",  consumes |-> <<m2>>,     precursors |-> <<m1>>],
      [rev |-> "t_dup",    consumes |-> <<m1>>,     precursors |-> <<m2, m2>>],
      [rev |-> "t_noop",   consumes |-> <<m2>>,     precursors |-> <<m2>>],
      [rev |-> "t_dead",   consumes |-> <<m1>>,     precursors |-> <<m5>>],
      [rev |-> "t_pair",   consumes |-> <<m2, m2>>, precursors |-> <<m3>>],
      [rev |-> "t_mixed",  consumes |-> <<m1, m2>>, precursors |-> <<m4>>],
      [rev |-> "t_wide",   consumes |-> <<m1, m2, m3, m4>>,
                           precursors |-> <<m3>>] }

(***************************************************************************)
(* Routes every behaviour must record.  Each is within MaxSteps and the     *)
(* node budget, and each is lost by at least one of the decoys:             *)
(*                                                                          *)
(*   <<t_chain, t_finish>>   m1 -> m2 -> m3, the plain two-step route       *)
(*   <<t_dup, t_pair>>       m1 -> m2 + m2 -> m3, which only survives if    *)
(*                           the visited key keeps duplicates               *)
(*   <<t_dup, t_finish, t_finish>>  the same disconnection resolved one     *)
(*                           fragment at a time, finishing exactly at       *)
(*                           MaxSteps = 3                                   *)
(***************************************************************************)
MCExpected ==
    { <<"t_chain", "t_finish">>,
      <<"t_dup", "t_pair">>,
      <<"t_dup", "t_finish", "t_finish">> }

CONSTANTS KeyDropsDuplicates, KeyDropsDepth, DepthBeforeComplete,
          CompleteOnFirstOnly, DepthNotIncremented

VARIABLES queue, routes, visited, nodes

INSTANCE Retrosynthesis WITH
    Mol         <- MCMol,
    Target      <- MCTarget,
    Available   <- MCAvailable,
    Reverse     <- MCReverse,
    MaxSteps    <- 3,
    MaxArity    <- 3,
    MaxNodes    <- 40,
    TopK        <- 2,
    MaxFrontier <- 4,
    Expected    <- MCExpected

=============================================================================
