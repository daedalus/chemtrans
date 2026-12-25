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
(***************************************************************************)
EXTENDS Naturals, Sequences, FiniteSets

CONSTANTS m1, m2, m3, m4, m5

MCMol       == {m1, m2, m3, m4, m5}
MCTarget    == m1
MCAvailable == {m3, m4}

MCReverse ==
    { [rev |-> "t_split",  product |-> m1, precursors |-> <<m3, m4>>],
      [rev |-> "t_chain",  product |-> m1, precursors |-> <<m2>>],
      [rev |-> "t_finish", product |-> m2, precursors |-> <<m3>>],
      [rev |-> "t_cycle",  product |-> m2, precursors |-> <<m1>>],
      [rev |-> "t_dup",    product |-> m1, precursors |-> <<m2, m2>>],
      [rev |-> "t_noop",   product |-> m2, precursors |-> <<m2>>],
      [rev |-> "t_dead",   product |-> m1, precursors |-> <<m5>>] }

VARIABLES queue, routes, visited, nodes

INSTANCE Retrosynthesis WITH
    Mol         <- MCMol,
    Target      <- MCTarget,
    Available   <- MCAvailable,
    Reverse     <- MCReverse,
    MaxSteps    <- 3,
    MaxNodes    <- 40,
    TopK        <- 2,
    MaxFrontier <- 4

=============================================================================
