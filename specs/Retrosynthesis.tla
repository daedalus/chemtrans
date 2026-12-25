-------------------------- MODULE Retrosynthesis --------------------------
(***************************************************************************)
(* A TLA+ model of the bounded retrosynthesis search in                     *)
(* `ChemTransEngine.synthesize` (chemtrans/engine.py).                      *)
(*                                                                          *)
(* The model abstracts chemistry away entirely.  Molecules are opaque       *)
(* identities standing for canonical SMILES strings, and a reverse reaction *)
(* template is an uninterpreted relation from one product molecule to a     *)
(* sequence of precursor molecules.  Whether a transformation is chemically *)
(* real is out of scope here, exactly as it is out of scope for the search  *)
(* loop: the loop only moves graph-level hypotheses around.                 *)
(*                                                                          *)
(* What is modelled is the control structure the Python code actually has:  *)
(*                                                                          *)
(*   - a FIFO queue of (frontier, steps, depth) search states;              *)
(*   - a node budget consumed by every pop, including popped states that    *)
(*     are then discarded;                                                  *)
(*   - the order of the four checks after a pop (completeness, then the     *)
(*     depth bound, then the visited set, then expansion);                   *)
(*   - a visited set keyed by (frontier-as-a-multiset, depth);              *)
(*   - the no-op guard that drops a single precursor equal to its product;  *)
(*   - a frontier that is a list, so a molecule may occur more than once,   *)
(*     and from which expansion removes only the first occurrence.          *)
(***************************************************************************)
EXTENDS Naturals, Sequences, FiniteSets

CONSTANTS
    Mol,          \* Finite set of abstract molecule identities.
    Target,       \* The synthesis target; element of Mol.
    Available,    \* Starting materials; subset of Mol.
    Reverse,      \* Curated reverse rules, see ReverseOK below.
    MaxSteps,     \* Disconnection depth bound (`max_steps`).
    MaxNodes,     \* Node budget (`max_nodes`).
    MaxArity,     \* Widest reverse rule tried (`MAX_REVERSE_ARITY`).
    TopK,         \* Route cap (`top_k`); the loop stops at TopK * 4 routes.
    MaxFrontier   \* Model-only bound, see FrontierConstraint below.

(***************************************************************************)
(* A reverse rule is a record: applying `rule.rev` to the molecules          *)
(* `rule.consumes` yields the precursor sequence `rule.precursors`.  In the  *)
(* implementation one template can return several precursor sets for one     *)
(* input, so several rules may share a `consumes`.  `rev` names the template *)
(* the rule came from, which is what a ReactionStep records.                 *)
(*                                                                          *)
(* `consumes` is a sequence because a reverse template matches its reactant *)
(* templates positionally, and it may repeat a molecule: a disconnection    *)
(* taking two equivalents of one species has consumes = <<m, m>>.           *)
(***************************************************************************)
Range(s) == {s[i] : i \in 1..Len(s)}

(* The number of times `x` occurs in sequence `s`. *)
Count(s, x) == Cardinality({i \in 1..Len(s) : s[i] = x})

(* Stated element-wise rather than as a subset of                           *)
(* [rev: STRING, product: Mol, precursors: Seq(Mol)], because that record   *)
(* set is infinite and TLC would try to enumerate it.                        *)
ReverseOK ==
    /\ IsFiniteSet(Reverse)
    /\ \A r \in Reverse :
         /\ DOMAIN r = {"rev", "consumes", "precursors"}
         /\ r.consumes # <<>>
         /\ Range(r.consumes) \subseteq Mol
         /\ Range(r.precursors) \subseteq Mol

ASSUME /\ IsFiniteSet(Mol)
       /\ Target \in Mol
       /\ Available \subseteq Mol
       /\ ReverseOK
       /\ MaxSteps \in Nat \ {0}
       /\ MaxNodes \in Nat \ {0}
       /\ MaxArity \in Nat \ {0}
       /\ TopK \in Nat \ {0}
       /\ MaxFrontier \in Nat \ {0}

VARIABLES
    queue,    \* Sequence of search states, the FIFO `deque`.
    routes,   \* Sequence of recorded complete routes.
    visited,  \* Set of (frontier-multiset, depth) keys already expanded.
    nodes     \* Count of states popped so far.

vars == <<queue, routes, visited, nodes>>

-----------------------------------------------------------------------------
(* Helpers *)

(* Python's `visited` key is built with `sorted(...)` over the frontier's
   canonical SMILES, so it keeps duplicates and discards order: a multiset.
   Modelled as the occurrence count of each molecule. *)
MultisetKey(s) == [m \in Mol |-> Count(s, m)]

(* Remove the first occurrence of `x`, matching the `next(i for i, m in ...)`
   / `pop(idx)` pair in the implementation. *)
RemoveFirst(s, x) ==
    LET idx == CHOOSE i \in 1..Len(s) : /\ s[i] = x
                                        /\ \A j \in 1..(i-1) : s[j] # x
    IN SubSeq(s, 1, idx - 1) \o SubSeq(s, idx + 1, Len(s))

(* Remove one occurrence of `x` if there is one, else leave the sequence as
   it is.  A molecule asked for more often than the frontier holds it takes
   only what is there: the rest is surplus from the same step, which is the
   `_without` helper's rule. *)
RemoveOne(s, x) == IF \E i \in 1..Len(s) : s[i] = x THEN RemoveFirst(s, x) ELSE s

RECURSIVE RemoveConsumed(_, _)
RemoveConsumed(s, c) ==
    IF c = <<>> THEN s ELSE RemoveConsumed(RemoveOne(s, Head(c)), Tail(c))

(* The unresolved frontier: molecules that are not starting materials. *)
Unresolved(s) == SelectSeq(s, LAMBDA m : m \notin Available)

(* Again element-wise: Seq(Mol) is infinite. *)
IsSearchState(st) ==
    /\ DOMAIN st = {"frontier", "steps", "depth"}
    /\ Range(st.frontier) \subseteq Mol
    /\ st.depth \in Nat

-----------------------------------------------------------------------------
(* Initial state: the queue holds the target alone, at depth 0. *)

Init ==
    /\ queue   = << [frontier |-> <<Target>>, steps |-> <<>>, depth |-> 0] >>
    /\ routes  = <<>>
    /\ visited = {}
    /\ nodes   = 0

-----------------------------------------------------------------------------
(* The `while queue and nodes < max_nodes and len(routes) < top_k * 4` guard. *)

Searching ==
    /\ queue # <<>>
    /\ nodes < MaxNodes
    /\ Len(routes) < TopK * 4

Head_ == Head(queue)

(* Every pop spends one node, whatever the state's fate. *)
Pop == /\ queue' = Tail(queue)
       /\ nodes' = nodes + 1

(*-------------------------------------------------------------------------*)
(* 1. Complete route.  Note that this check precedes the visited check, so   *)
(*    an equivalent complete state reached twice is recorded twice; the      *)
(*    implementation de-duplicates afterwards, outside the loop.             *)
(*-------------------------------------------------------------------------*)
RecordRoute ==
    /\ Searching
    /\ Unresolved(Head_.frontier) = <<>>
    /\ Pop
    /\ routes' = Append(routes, [ steps     |-> Head_.steps,
                                  materials |-> Range(Head_.frontier),
                                  depth     |-> Head_.depth ])
    /\ UNCHANGED visited

(*-------------------------------------------------------------------------*)
(* 2. Depth bound reached: the state is dropped without being expanded and   *)
(*    without being marked visited.                                          *)
(*-------------------------------------------------------------------------*)
DropAtMaxDepth ==
    /\ Searching
    /\ Unresolved(Head_.frontier) # <<>>
    /\ Head_.depth >= MaxSteps
    /\ Pop
    /\ UNCHANGED <<routes, visited>>

(*-------------------------------------------------------------------------*)
(* 3. Already expanded at this depth.                                        *)
(*-------------------------------------------------------------------------*)
StateKey(st) == <<MultisetKey(st.frontier), st.depth>>

DropVisited ==
    /\ Searching
    /\ Unresolved(Head_.frontier) # <<>>
    /\ Head_.depth < MaxSteps
    /\ StateKey(Head_) \in visited
    /\ Pop
    /\ UNCHANGED <<routes, visited>>

(*-------------------------------------------------------------------------*)
(* 4. Expand the first unresolved molecule by every applicable reverse rule. *)
(*-------------------------------------------------------------------------*)
Current == Head(Unresolved(Head_.frontier))

(* Rules the implementation would actually enqueue a successor for.

   The rule must consume the molecule under expansion, so that the step does
   something about it.  Every species it consumes must be on the frontier:
   reactant tuples are drawn from there, so a rule naming a molecule that is
   absent can never be assembled.  Repetition inside `consumes` is fine and
   needs no second frontier copy.  Rules wider than MaxArity are not tried,
   and a disconnection handing back exactly what it took is skipped. *)
Applicable ==
    { r \in Reverse :
        /\ Len(r.consumes) <= MaxArity
        /\ \E i \in 1..Len(r.consumes) : r.consumes[i] = Current
        /\ Range(r.consumes) \subseteq Range(Head_.frontier)
        /\ r.precursors # <<>>
        /\ MultisetKey(r.precursors) # MultisetKey(r.consumes) }

Successor(r) ==
    [ frontier |-> RemoveConsumed(Head_.frontier, r.consumes) \o r.precursors,
      steps    |-> Append(Head_.steps, r.rev),
      depth    |-> Head_.depth + 1 ]

(* The implementation enqueues one successor per applicable rule, in template
   order, within a single loop iteration.  Order among them does not affect
   the properties below, so the model appends them in an arbitrary order via
   a permutation of the applicable set. *)
Orderings(S) ==
    { f \in [1..Cardinality(S) -> S] :
        \A a, b \in 1..Cardinality(S) : a # b => f[a] # f[b] }

Expand ==
    /\ Searching
    /\ Unresolved(Head_.frontier) # <<>>
    /\ Head_.depth < MaxSteps
    /\ StateKey(Head_) \notin visited
    /\ visited' = visited \union {StateKey(Head_)}
    /\ \E ord \in Orderings(Applicable) :
         queue' = Tail(queue) \o [ i \in 1..Cardinality(Applicable) |->
                                     Successor(ord[i]) ]
    /\ nodes' = nodes + 1
    /\ UNCHANGED routes

Next == \/ RecordRoute
        \/ DropAtMaxDepth
        \/ DropVisited
        \/ Expand
        \/ (~Searching /\ UNCHANGED vars)   \* the loop has stopped

Spec == Init /\ [][Next]_vars /\ WF_vars(Next)

-----------------------------------------------------------------------------
(* Model-only bound.                                                        *)
(*                                                                          *)
(* The implementation puts NO bound on frontier length.  A disconnection     *)
(* replaces one molecule with several, so the frontier can grow with every   *)
(* step; only MaxSteps and the MaxNodes budget keep the search finite.       *)
(*                                                                          *)
(* MCRetrosynthesis.cfg deliberately does NOT apply this constraint.  With   *)
(* MaxSteps = 3 and at most two precursors per rule the frontier cannot      *)
(* exceed four molecules anyway, so the bound is not binding there -- the    *)
(* state count is identical with and without it.  That matters because a    *)
(* state constraint truncates behaviours, and a truncated behaviour can      *)
(* make a non-terminating search look terminating, which would quietly       *)
(* hollow out the Termination property below.  Apply this constraint only    *)
(* to instances whose rules can grow the frontier without bound, and treat   *)
(* Termination as unchecked for those.                                      *)
(***************************************************************************)
FrontierConstraint ==
    \A i \in 1..Len(queue) : Len(queue[i].frontier) <= MaxFrontier

-----------------------------------------------------------------------------
(* Invariants *)

TypeOK ==
    /\ \A i \in 1..Len(queue) : IsSearchState(queue[i])
    /\ nodes \in Nat
    /\ \A k \in visited :
         /\ DOMAIN k[1] = Mol
         /\ \A m \in Mol : k[1][m] \in Nat
         /\ k[2] \in Nat

(* The node budget is never overspent. *)
NodesBounded == nodes <= MaxNodes

(* No state is ever enqueued past the disconnection bound.  States are
   enqueued at depth+1 only when depth < MaxSteps, so MaxSteps is the
   ceiling. *)
DepthBounded == \A i \in 1..Len(queue) : queue[i].depth <= MaxSteps

(* A route's step count equals the depth it was found at, and respects the
   bound.  This is the property that would break if the depth bound were
   checked before the completeness check instead of after. *)
RouteDepthSound ==
    \A i \in 1..Len(routes) :
        /\ Len(routes[i].steps) = routes[i].depth
        /\ routes[i].depth <= MaxSteps

(* The central soundness property: a route is only ever recorded when every
   molecule left on its frontier is a starting material.  A disconnection
   that yields two fragments must have had both resolved.  An earlier
   formulation of this search, which tracked only one molecule rather than
   the whole frontier, violated exactly this. *)
RouteComplete ==
    \A i \in 1..Len(routes) : routes[i].materials \subseteq Available

(* The route cap is respected: the loop stops collecting at TopK * 4. *)
RoutesBounded == Len(routes) <= TopK * 4

Safety ==
    /\ TypeOK
    /\ NodesBounded
    /\ DepthBounded
    /\ RouteDepthSound
    /\ RouteComplete
    /\ RoutesBounded

-----------------------------------------------------------------------------
(* Liveness *)

(* The search always stops: it cannot spin forever enqueueing work.  With a
   cyclic reverse rule set this depends on the node budget, which is what
   makes MaxNodes load-bearing rather than merely defensive. *)
Termination == <>[](~Searching)

=============================================================================
