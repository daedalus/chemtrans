"""Illustrative API wiring. This is NOT a chemically validated reaction."""
from chemtrans import ChemTransEngine, ReactionTemplate

engine = ChemTransEngine()
engine.register_template(ReactionTemplate(
    name="illustrative_alkene_graph_edit",
    reaction_smarts="[C:1]=[C:2]>>[C:1]-[C:2]",
    reaction_class="illustrative_graph_edit",
    evidence="hypothesis",
    confidence=0.1,
    notes="Graph edit only; atom/charge balance and real conditions are absent.",
))
for prediction in engine.predict(["C=C"]):
    print(prediction.template_name, [p.canonical_smiles for p in prediction.products])
