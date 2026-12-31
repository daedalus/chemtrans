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
    MaxFrontier,  \* Model-only bound, see FrontierConstraint below.
    Expected,     \* Step sequences the search must find, see RoutesFound.
    \* Decoy switches.  All FALSE model the implementation; each TRUE injects
    \* one plausible defect and must make TLC report a violation.  See the
    \* `*_decoy.cfg` files and "Decoys" at the end of this module.
    KeyDropsDuplicates,
    KeyDropsDepth,
    DepthBeforeComplete,
    CompleteOnFirstOnly,
    DepthNotIncremented

(***************************************************************************)
(* A reverse rule is a record: applying `rule.rev` to the molecules          *)
(* `rule.consumes` yields the precursor sequence `rule.precursors`.  In the  *)
(* implementation one template can return several precursor sets for one     *)
(* input, so several rules may share a `consumes`.  `rev` names the template *)
(* the rule came from, which is what a ReactionStep records.                 *)
(*                                                                          *)
(* `Reverse` is the rule set the search may expand, and the implementation  *)
(* now fills it from two kinds of curated rule: a `reverse_smarts` on a     *)
(* reversible template, and a `disconnection_smarts`, which claims a        *)
(* forward route and not that the reaction reverses.  The distinction is    *)
(* chemical and is recorded on each step; the loop treats both the same,    *)
(* so it changes which rules are in `Reverse` and nothing this model says   *)
(* about the queue, the budget, the visited key or the order of the checks. *)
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
       /\ KeyDropsDuplicates \in BOOLEAN
       /\ KeyDropsDepth \in BOOLEAN
       /\ DepthBeforeComplete \in BOOLEAN
       /\ CompleteOnFirstOnly \in BOOLEAN
       /\ DepthNotIncremented \in BOOLEAN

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

(* A state is complete when nothing on its frontier still has to be made.
   `CompleteOnFirstOnly` is the decoy: an earlier formulation of this search
   tracked only the molecule under expansion and declared the route done as
   soon as that one was a starting material, leaving its siblings unmade. *)
Complete(st) ==
    IF CompleteOnFirstOnly
    THEN Head(st.frontier) \in Available
    ELSE Unresolved(st.frontier) = <<>>

(* The frontier half of the visited key.  `KeyDropsDuplicates` is the decoy:
   a key built from the set of canonical SMILES rather than the sorted list
   collapses <<m, m>> onto <<m>>, so one of the two states is dropped and
   every route through it is lost. *)
FrontierKey(s) ==
    IF KeyDropsDuplicates
    THEN [m \in Mol |-> IF Count(s, m) > 0 THEN 1 ELSE 0]
    ELSE MultisetKey(s)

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
AtDepthBound(st) == st.depth >= MaxSteps

RecordRoute ==
    /\ Searching
    /\ Complete(Head_)
    /\ ~(DepthBeforeComplete /\ AtDepthBound(Head_))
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
    /\ AtDepthBound(Head_)
    /\ (DepthBeforeComplete \/ ~Complete(Head_))
    /\ Pop
    /\ UNCHANGED <<routes, visited>>

(*-------------------------------------------------------------------------*)
(* 3. Already expanded at this depth.                                        *)
(*-------------------------------------------------------------------------*)
(* `KeyDropsDepth` is the decoy: without the depth, a frontier first reached
   deep in the search blocks the same frontier reached later by a shorter
   route, which the depth-indexed key admits. *)
StateKey(st) ==
    IF KeyDropsDepth
    THEN <<FrontierKey(st.frontier), 0>>
    ELSE <<FrontierKey(st.frontier), st.depth>>

(* A popped state is expanded only when it is neither complete nor at the
   bound; both decoy orderings agree on that, they disagree on which of the
   two earlier branches claims a state that is both. *)
Pending(st) == ~Complete(st) /\ ~AtDepthBound(st)

DropVisited ==
    /\ Searching
    /\ Pending(Head_)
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
      depth    |-> IF DepthNotIncremented THEN Head_.depth
                                          ELSE Head_.depth + 1 ]

(* The implementation enqueues one successor per applicable rule, in template
   order, within a single loop iteration.  Order among them does not affect
   the properties below, so the model appends them in an arbitrary order via
   a permutation of the applicable set. *)
Orderings(S) ==
    { f \in [1..Cardinality(S) -> S] :
        \A a, b \in 1..Cardinality(S) : a # b => f[a] # f[b] }

Expand ==
    /\ Searching
    /\ Pending(Head_)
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
(* Decoys                                                                   *)
(*                                                                          *)
(* Every switch below is FALSE in MCRetrosynthesis.cfg.  Each decoy cfg sets *)
(* exactly one of them TRUE and names the property TLC must report violated. *)
(* A decoy that passes means the model has stopped discriminating, so CI     *)
(* fails on a decoy TLC accepts just as it fails on a model TLC rejects.  An *)
(* oracle that cannot fail is not an oracle.                                 *)
(*                                                                          *)
(*   KeyDropsDuplicates   visited key as the SET of frontier SMILES, not     *)
(*                        the sorted list                                    *)
(*                        -> RoutesFound: <<m2, m2>> collapses onto <<m2>>   *)
(*                           and one of the two routes through them is lost  *)
(*   DepthBeforeComplete  depth bound tested before the completeness test    *)
(*                        -> RoutesFound: a route finishing exactly at       *)
(*                           MaxSteps is thrown away unrecorded              *)
(*   CompleteOnFirstOnly  completeness judged on the head of the frontier     *)
(*                        -> RouteComplete: fragments left unmade            *)
(*   DepthNotIncremented  successors keep their parent's depth                *)
(*                        -> RouteDepthSound: a route's steps outgrow the    *)
(*                           depth it is recorded at                         *)
(*                                                                          *)
(* KeyDropsDepth (the visited key without its depth) was written as a fifth  *)
(* decoy and is not one: see MCRetrosynthesis_depthlesskey.cfg, which checks  *)
(* it as a model.                                                            *)
(*                                                                          *)
(* Three gaps, stated rather than papered over:                              *)
(*                                                                          *)
(*   - the no-op guard in Applicable has no decoy cfg.  Removing it enlarges *)
(*     the reachable state space past what TLC gets through on this          *)
(*     instance, so whether it is load-bearing for any property here is      *)
(*     UNKNOWN, not established either way.                                  *)
(*   - the MaxArity cap has no decoy cfg: raising it past the widest rule    *)
(*     only adds routes, and no property of this instance distinguishes it.  *)
(*   - a rule that matches and then yields a product RDKit will not          *)
(*     sanitize is, in this model, a rule that did not apply: Applicable is  *)
(*     an abstract relation over abstract molecules and has no notion of     *)
(*     valence.  The behaviour where it does not fire is legal here and      *)
(*     violates nothing, so the amadori_rearrangement bug -- a product       *)
(*     pattern that kept the explicit hydrogen a stereocentre writes, and    *)
(*     so returned nothing for every real sugar -- was invisible to TLC and  *)
(*     would be again.  This gap cannot be closed at this level of           *)
(*     abstraction: closing it means modelling valence, which is RDKit's     *)
(*     job.  It belongs to the fuzzer, where                                 *)
(*     a_defined_stereocentre_does_not_stop_a_template now covers it.        *)
(*     The same holds in the other direction: a rule that fires where it     *)
(*     should not -- acetal_formation on CO2 -- is, here, a rule that        *)
(*     applied, which is also legal.  Applicable says nothing about which    *)
(*     substrates a SMARTS pattern ought to match, so neither over- nor      *)
(*     under-matching is a property this model can have an opinion about.    *)
(***************************************************************************)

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

-----------------------------------------------------------------------------
(* Completeness                                                             *)
(*                                                                          *)
(* Safety alone is a weak oracle here: a search that records nothing at all *)
(* satisfies every invariant above.  `Expected` names step sequences the    *)
(* instance's rule set puts within the depth bound and the node budget, and *)
(* every one of them must be recorded in every behaviour -- including the   *)
(* orderings of successors least favourable to it.  This is the property    *)
(* the visited-key decoys violate: they are indistinguishable from the      *)
(* implementation as far as safety goes, and silently lose routes.          *)
(***************************************************************************)
StepSeqs == { routes[i].steps : i \in 1..Len(routes) }

RoutesFound == <>(Expected \subseteq StepSeqs)

=============================================================================
