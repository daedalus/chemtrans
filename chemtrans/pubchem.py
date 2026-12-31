"""PubChem cross-references for the molecules `library.py` names.

Every molecule written into a `KnownReaction` or a `Shelf` has a row here,
keyed by its canonical SMILES. A row carries the molecule's InChIKey, which
RDKit computes and PubChem indexes, and its CID when one has been confirmed.

A CID is never written from memory. It is entered only by
`tools/pubchem_refs.py resolve` (PUG REST, looked up by InChIKey and checked
back against it), or by hand after a source was found that lists that CID
beside the same InChIKey; `source` says which. A molecule with no CID still
has a reference: `lookup_url` is the PUG REST query that returns it.

`_REFS` is generated. `tools/pubchem_refs.py` finds the molecules with `ast`,
rewrites only the rows below, and `check` fails when `library.py` and this
table disagree. Molecules named only in prose, such as a `Decoy`'s
counterexample, are not covered.

A reference says which compound PubChem files a structure under. It does not
say the reaction in `library.py` is recorded there, or that it occurs.
"""

from __future__ import annotations

from dataclasses import dataclass

PAGE = "https://pubchem.ncbi.nlm.nih.gov/compound"
REST = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"


@dataclass(frozen=True)
class PubChemRef:
    """One molecule's PubChem reference.

    `source` is `"pug"` for a CID resolved and checked through PUG REST,
    `"web"` for one confirmed by hand against a page that lists the CID and
    the InChIKey together, and empty when there is no CID.
    """

    smiles: str
    inchikey: str
    cid: int | None = None
    source: str = ""

    @property
    def page_url(self) -> str | None:
        """The compound page, or None while the CID is unconfirmed."""
        return None if self.cid is None else f"{PAGE}/{self.cid}"

    @property
    def lookup_url(self) -> str:
        """PUG REST query for this molecule's CIDs, by InChIKey."""
        return f"{REST}/compound/inchikey/{self.inchikey}/cids/TXT"

    def to_dict(self) -> dict:
        return {
            "smiles": self.smiles,
            "inchikey": self.inchikey,
            "cid": self.cid,
            "source": self.source,
            "page_url": self.page_url,
            "lookup_url": self.lookup_url,
        }


def refs() -> list[PubChemRef]:
    """Every registered reference, in SMILES order."""
    return [PubChemRef(smiles, *row) for smiles, row in sorted(_REFS.items())]


def ref(smiles: str) -> PubChemRef:
    """The reference for one molecule.

    An exact canonical SMILES is looked up as written. Anything else is
    canonicalized first, which needs RDKit: `CCO` and `OCC` are one row.
    """
    row = _REFS.get(smiles)
    if row is None:
        from .chemistry import parse_molecule

        canonical = parse_molecule(smiles).canonical_smiles
        row = _REFS.get(canonical)
        if row is None:
            raise KeyError(
                f"No PubChem reference for {smiles!r}. Only molecules "
                "named in library.py are registered; "
                "`python tools/pubchem_refs.py write` adds a new one."
            )
        smiles = canonical
    return PubChemRef(smiles, *row)


# smiles -> (InChIKey, CID or None, source). Generated: edit with
# `python tools/pubchem_refs.py`, not by hand.
_REFS: dict[str, tuple[str, int | None, str]] = {
    "Br": ("CPELXLSAUQHCOX-UHFFFAOYSA-N", None, ""),
    "BrBr": ("GDTBXPJZTBHREO-UHFFFAOYSA-N", None, ""),
    "BrCCBr": ("PAAZPARNPHGIKF-UHFFFAOYSA-N", None, ""),
    "Brc1ccccc1": ("QARVLSVVCXYDNA-UHFFFAOYSA-N", None, ""),
    "C": ("VNWKTOKETHGBQD-UHFFFAOYSA-N", None, ""),
    "C#C": ("HSFWRNGVRCDJHI-UHFFFAOYSA-N", None, ""),
    "C#CC": ("MWWATHDPGQKSAR-UHFFFAOYSA-N", None, ""),
    "C#N": ("LELOWRISYMNNSU-UHFFFAOYSA-N", None, ""),
    "C1=CCCCC1": ("HGCIXCUEYOPUTN-UHFFFAOYSA-N", None, ""),
    "C1CO1": ("IAYPIBMASNFSPL-UHFFFAOYSA-N", None, ""),
    "C=C": ("VGGSQFUCUMXWEO-UHFFFAOYSA-N", None, ""),
    "C=CC": ("QQONPFPTGQHPMA-UHFFFAOYSA-N", None, ""),
    "C=CC(Br)CBr": ("ZBQFRDTZYRRHRU-UHFFFAOYSA-N", None, ""),
    "C=CC1CC=CCC1": ("BBDKZWKEPDTENS-UHFFFAOYSA-N", None, ""),
    "C=CC=C": ("KAKZBPTYRLMSJV-UHFFFAOYSA-N", None, ""),
    "C=CC=O": ("HGINCPLSRVDWNT-UHFFFAOYSA-N", None, ""),
    "C=CCC": ("VXNZUUAINFGPBY-UHFFFAOYSA-N", None, ""),
    "CBr": ("GZUXJHMPEANEGY-UHFFFAOYSA-N", None, ""),
    "CC": ("OTMSDBZUPAUEDD-UHFFFAOYSA-N", None, ""),
    "CC#N": ("WEVYAHXRMPXWCK-UHFFFAOYSA-N", None, ""),
    "CC(=O)Cl": ("WETWJCDKMRHUPV-UHFFFAOYSA-N", None, ""),
    "CC(=O)O": ("QTBSBXVTEAMEQO-UHFFFAOYSA-N", None, ""),
    "CC(=O)OC(C)=O": ("WFDIJRYMOXRFFG-UHFFFAOYSA-N", None, ""),
    "CC(=O)OC(C)OC(C)=O": ("ACKALUBLCWJVNB-UHFFFAOYSA-N", None, ""),
    "CC(=O)ON1C(=O)CCC1=O": ("SIFCHNIAAPMMKG-UHFFFAOYSA-N", None, ""),
    "CC(=O)[O-]": ("QTBSBXVTEAMEQO-UHFFFAOYSA-M", None, ""),
    "CC(=O)c1ccccc1": ("KWOLFJPFCHCOCG-UHFFFAOYSA-N", None, ""),
    "CC(C)=O": ("CSCPPACGZOOCGX-UHFFFAOYSA-N", None, ""),
    "CC(C)C": ("NNPPMTNAJDCUHE-UHFFFAOYSA-N", None, ""),
    "CC(C)O": ("KFZMGEQAYNKOFK-UHFFFAOYSA-N", None, ""),
    "CC(N)=O": ("DLFVBJFMPXGRIB-UHFFFAOYSA-N", None, ""),
    "CC(O)CC=O": ("HSJKGGMUJITCBW-UHFFFAOYSA-N", None, ""),
    "CC=N": ("MPAYEWNVIPXRDP-UHFFFAOYSA-N", None, ""),
    "CC=NC": ("OHACMJAMDKRMSW-UHFFFAOYSA-N", None, ""),
    "CC=O": ("IKHGUXGNUITLKF-UHFFFAOYSA-N", None, ""),
    "CCBr": ("RDHPKYGYEGBMSE-UHFFFAOYSA-N", None, ""),
    "CCCC": ("IJDNQMDRQITEOD-UHFFFAOYSA-N", None, ""),
    "CCN": ("QUSNBJAOOMFDIB-UHFFFAOYSA-N", None, ""),
    "CCO": ("LFQSCWFLJHTTHZ-UHFFFAOYSA-N", 702, "web"),
    "CCOC": ("XOBKSJJDNFUZPF-UHFFFAOYSA-N", None, ""),
    "CCOC(C)(C)OCC": ("FGQLGYBGTRHODR-UHFFFAOYSA-N", None, ""),
    "CCOC(C)=O": ("XEKOWRVHYACXOJ-UHFFFAOYSA-N", None, ""),
    "CCOC(C)O": ("CAFAOQIVXSSFSY-UHFFFAOYSA-N", None, ""),
    "CCOC(C)OC(C)=O": ("FAIARWOGQAQTPS-UHFFFAOYSA-N", None, ""),
    "CCOC(C)OCC": ("DHKHKXVYLBGOIT-UHFFFAOYSA-N", None, ""),
    "CCOCC": ("RTZKZFJDLAIYFH-UHFFFAOYSA-N", None, ""),
    "CCl": ("NEHMKBQYUWJMIP-UHFFFAOYSA-N", None, ""),
    "CI": ("INQOMBQAUSQDDS-UHFFFAOYSA-N", None, ""),
    "CN": ("BAVYZALUXZFZLV-UHFFFAOYSA-N", None, ""),
    "CN=C(C)C": ("GPASKFIFXOCRNP-UHFFFAOYSA-N", None, ""),
    "CN=C[C@H](O)[C@@H](O)[C@H](O)[C@H](O)CO": ("RKMBAGSNCOGHAE-BDVNFPICSA-N", None, ""),
    "CNC": ("ROSDSFDQCJNGOL-UHFFFAOYSA-N", None, ""),
    "CNC(C)=O": ("OHLUUHNLEMFGTQ-UHFFFAOYSA-N", None, ""),
    "CNCC(=O)[C@@H](O)[C@H](O)[C@H](O)CO": ("KJPUOMSDQAYQLZ-FSDSQADBSA-N", None, ""),
    "CNc1ccccc1": ("AFBPFSWMIHJQDM-UHFFFAOYSA-N", None, ""),
    "CO": ("OKKJLVBELUTLKV-UHFFFAOYSA-N", None, ""),
    "COC(C)OC": ("SPEUIVXLLWOEMJ-UHFFFAOYSA-N", None, ""),
    "C[NH3+]": ("BAVYZALUXZFZLV-UHFFFAOYSA-O", None, ""),
    "Cc1ccccc1": ("YXFVVABEGXRONW-UHFFFAOYSA-N", None, ""),
    "Cl": ("VEXZGXHMUGYJMC-UHFFFAOYSA-N", None, ""),
    "ClCl": ("KZBUYRJDOAKODT-UHFFFAOYSA-N", None, ""),
    "FF": ("PXGOKWXKJXAPGV-UHFFFAOYSA-N", None, ""),
    "F[Xe]F": ("IGELFKKMDLGCJO-UHFFFAOYSA-N", None, ""),
    "II": ("PNDPGZBMCMUPRI-UHFFFAOYSA-N", None, ""),
    "N": ("QGZKDVFQNNGYKY-UHFFFAOYSA-N", None, ""),
    "N#CCC=C[O-]": ("ZQRCECACYULUGI-UHFFFAOYSA-M", None, ""),
    "NCCCNCCCCN(CCCN)C(=O)c1cccc(=O)n1O": ("BRYZKYRUCAQSGM-UHFFFAOYSA-N", None, ""),
    "NCCCNCCCCNCCCN": ("PFNFFQXMRSDOHW-UHFFFAOYSA-N", None, ""),
    "NCCCNCCCCNCCCNC(=O)c1cccc(=O)n1O": ("MCYJFEWPDYUKMH-UHFFFAOYSA-N", None, ""),
    "Nc1ccccc1": ("PAYRUJLWNCNPSJ-UHFFFAOYSA-N", None, ""),
    "O": ("XLYOFNOQVPJJNP-UHFFFAOYSA-N", 962, "web"),
    "O=BOB=O": ("JKWMSGQKBLHBQQ-UHFFFAOYSA-N", None, ""),
    "O=C(CO)[C@@H](O)[C@H](O)[C@H](O)CO": ("BJHIKXHVCXFQLS-UYFOZJQFSA-N", None, ""),
    "O=C(ON1C(=O)CCC1=O)c1cccc(=O)n1O": ("MEUJXOGSJMAZII-UHFFFAOYSA-N", None, ""),
    "O=C([O-])O": ("BVKZGUZCCUSVTD-UHFFFAOYSA-M", None, ""),
    "O=C([O-])c1ccccc1": ("WPYMKLBDIGXBTP-UHFFFAOYSA-M", None, ""),
    "O=C1CCC(=O)N1O": ("NQTADLQHYWFPDB-UHFFFAOYSA-N", None, ""),
    "O=C=O": ("CURLTUGMZLYLDI-UHFFFAOYSA-N", None, ""),
    "O=CO": ("BDAGIHXWWSANSR-UHFFFAOYSA-N", None, ""),
    "O=COO": ("SCKXCAADGDQQCS-UHFFFAOYSA-N", None, ""),
    "O=C[C@H](O)[C@@H](O)[C@H](O)[C@H](O)CO": ("GZCGUPFRVQAUEE-SLPGGIOYSA-N", None, ""),
    "O=Cc1ccccc1": ("HUMNYLRZRPPJDN-UHFFFAOYSA-N", None, ""),
    "O=O": ("MYMOFIZGZYHOMD-UHFFFAOYSA-N", None, ""),
    "O=P(c1ccccc1)(c1ccccc1)c1ccccc1": ("FIQMHBFVRAXMOP-UHFFFAOYSA-N", None, ""),
    "O=S(=O)(O)O": ("QAOWNCQODCNURD-UHFFFAOYSA-N", None, ""),
    "O=S(=O)(O)c1ccccc1": ("SRSXLGNVWSONIS-UHFFFAOYSA-N", None, ""),
    "O=[As]O[As]=O": ("IKWTVSLWAPBBKU-UHFFFAOYSA-N", None, ""),
    "O=[N+]([O-])O": ("GRYLNZFGIOXLOG-UHFFFAOYSA-N", None, ""),
    "O=[N+]([O-])[O-]": ("NHNBFGGVMKEFGY-UHFFFAOYSA-N", None, ""),
    "O=[O+][O-]": ("CBENFWSGALASAD-UHFFFAOYSA-N", None, ""),
    "O=[Se]=O": ("JPJALAQPGMAKDF-UHFFFAOYSA-N", None, ""),
    "O=[Te]=O": ("LAJZODKXOMJMPK-UHFFFAOYSA-N", None, ""),
    "OB(O)c1ccccc1": ("HXITXNWTGFUOAU-UHFFFAOYSA-N", None, ""),
    "OCCO": ("LYCAIKOWRPUZTN-UHFFFAOYSA-N", None, ""),
    "OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O": ("WQZGKKKJIJFFOK-VFUOTHLCSA-N", None, ""),
    "OCc1ccccc1": ("WVDDGKGOMKODPV-UHFFFAOYSA-N", None, ""),
    "Oc1ccccc1": ("ISWSIDIOOBJBQZ-UHFFFAOYSA-N", None, ""),
    "[2H]O[2H]": ("XLYOFNOQVPJJNP-ZSJDYOACSA-N", None, ""),
    "[2H][2H]": ("UFHFLCQGNIYNRP-VVKOMZTBSA-N", None, ""),
    "[3H]O[3H]": ("XLYOFNOQVPJJNP-PWCQTSIFSA-N", None, ""),
    "[3H][3H]": ("UFHFLCQGNIYNRP-JMRXTUGHSA-N", None, ""),
    "[Ac+3]": ("NBPXRFNLHVPTNL-UHFFFAOYSA-N", None, ""),
    "[Ac]": ("QQINRWTZWGJFDB-UHFFFAOYSA-N", None, ""),
    "[Ag+]": ("FOIXSVOLVBLSDH-UHFFFAOYSA-N", None, ""),
    "[Ag]": ("BQCADISMDOOEFD-UHFFFAOYSA-N", None, ""),
    "[Al+3]": ("REDXJYDRNCIFBQ-UHFFFAOYSA-N", None, ""),
    "[Al]": ("XAGFODPZIPBFFR-UHFFFAOYSA-N", None, ""),
    "[ArH+]": ("TVQSUVFYDVJWLI-UHFFFAOYSA-N", None, ""),
    "[Ar]": ("XKRFYHLGVUSROY-UHFFFAOYSA-N", None, ""),
    "[As]": ("RQNWIZPPADIBDY-UHFFFAOYSA-N", None, ""),
    "[At-]": ("VDAZFUUMKCQRLN-UHFFFAOYSA-N", None, ""),
    "[AtH]": ("PGLQOBBPBPTBQS-UHFFFAOYSA-N", None, ""),
    "[Au]": ("PCHJSUWPFVWCPO-UHFFFAOYSA-N", None, ""),
    "[B]": ("ZOXJGFHDIHLPTG-UHFFFAOYSA-N", None, ""),
    "[Ba+2]": ("XDFCIPNJCBUZJN-UHFFFAOYSA-N", None, ""),
    "[Ba]": ("DSAJWYNOEDNPEQ-UHFFFAOYSA-N", None, ""),
    "[Be]": ("ATBAMAFKBVZNFJ-UHFFFAOYSA-N", None, ""),
    "[Be]=[O]": ("LTPBRCUWZOMYOC-UHFFFAOYSA-N", None, ""),
    "[Bi]": ("JCXGWMGPZLAOME-UHFFFAOYSA-N", None, ""),
    "[Br-]": ("CPELXLSAUQHCOX-UHFFFAOYSA-M", None, ""),
    "[C-]#N": ("XFXPMWWXUTWYJX-UHFFFAOYSA-N", None, ""),
    "[C-]#[C-]": ("VWWMOACCGFHMEV-UHFFFAOYSA-N", None, ""),
    "[C-]#[O+]": ("UGFAIRIUMAVXCW-UHFFFAOYSA-N", None, ""),
    "[CH2-]C(C)=O": ("QWOJMRHUQHTCJG-UHFFFAOYSA-N", None, ""),
    "[CH2-][P+](c1ccccc1)(c1ccccc1)c1ccccc1": ("XYDYWTJEGDZLTH-UHFFFAOYSA-N", None, ""),
    "[Ca+2]": ("BHPQYMZQTOCNFJ-UHFFFAOYSA-N", None, ""),
    "[Ca]": ("OYPRJOBELJOOCE-UHFFFAOYSA-N", None, ""),
    "[Cd+2]": ("WLZRMCYVCSSEQC-UHFFFAOYSA-N", None, ""),
    "[Cd]": ("BDOSMKKIYDKNTQ-UHFFFAOYSA-N", None, ""),
    "[Ce]": ("GWXLDORMOJMVQZ-UHFFFAOYSA-N", None, ""),
    "[Cl-]": ("VEXZGXHMUGYJMC-UHFFFAOYSA-M", None, ""),
    "[Cl][Ag]": ("HKZLPVFGJNLROG-UHFFFAOYSA-M", None, ""),
    "[Cl][Nb]([Cl])([Cl])([Cl])[Cl]": ("YHBDIEWMOMLKOO-UHFFFAOYSA-I", None, ""),
    "[Cl][Pa]([Cl])([Cl])([Cl])[Cl]": ("QRPCDPJECLHYKR-UHFFFAOYSA-I", None, ""),
    "[Cl][Pd-2]([Cl])([Cl])[Cl]": ("RPYSFYBAYJBKCR-UHFFFAOYSA-J", None, ""),
    "[Cl][Pt-2]([Cl])([Cl])([Cl])([Cl])[Cl]": ("GBFHNZZOZWQQPA-UHFFFAOYSA-H", None, ""),
    "[Cl][Ta]([Cl])([Cl])([Cl])[Cl]": ("OEIMLTQPLAGXMX-UHFFFAOYSA-I", None, ""),
    "[Cl][Zn][Cl]": ("JIAARYAFYJHUJI-UHFFFAOYSA-L", None, ""),
    "[Co+2]": ("XLJKHNWPARRRJB-UHFFFAOYSA-N", None, ""),
    "[Co]": ("GUTLYIVDDKVIGB-UHFFFAOYSA-N", None, ""),
    "[Cr]": ("VYZAMTAEIAYCRO-UHFFFAOYSA-N", None, ""),
    "[Cs+]": ("NCMHKCKGHRPLCM-UHFFFAOYSA-N", None, ""),
    "[Cs]": ("TVFDJXOCXUVLDH-UHFFFAOYSA-N", None, ""),
    "[Cu+2]": ("JPVYNHNXODAKFH-UHFFFAOYSA-N", None, ""),
    "[Cu]": ("RYGMFSIKBFXOCR-UHFFFAOYSA-N", None, ""),
    "[F][Mg][F]": ("ORUIBWPALBXDOA-UHFFFAOYSA-L", None, ""),
    "[F][U]([F])([F])[F]": ("MZFRHHGRNOIMLW-UHFFFAOYSA-J", None, ""),
    "[Fe+2]": ("CWYNVVGOOAEACU-UHFFFAOYSA-N", None, ""),
    "[Fe]": ("XEEYBQQBJWHFJM-UHFFFAOYSA-N", None, ""),
    "[Fr+]": ("OCABHVDKBUNYTK-UHFFFAOYSA-N", None, ""),
    "[Fr]": ("KLMCZVJOEAUDNE-UHFFFAOYSA-N", None, ""),
    "[Ga+3]": ("CKHJYUSOUQDYEN-UHFFFAOYSA-N", None, ""),
    "[Ga]": ("GYHNNYVSQQEPJS-UHFFFAOYSA-N", None, ""),
    "[Ge]": ("GNPVGFCGXDBREM-UHFFFAOYSA-N", None, ""),
    "[H+]": ("GPRLSGONYQIRFK-UHFFFAOYSA-N", None, ""),
    "[H][H]": ("UFHFLCQGNIYNRP-UHFFFAOYSA-N", None, ""),
    "[Hf]": ("VBJZVLUMGGDVMO-UHFFFAOYSA-N", None, ""),
    "[Hg]": ("QSHDDOUJBYECFT-UHFFFAOYSA-N", None, ""),
    "[I-]": ("XMBWDFGMSWQBCA-UHFFFAOYSA-M", None, ""),
    "[In+3]": ("RJMMFJHMVBOLGY-UHFFFAOYSA-N", None, ""),
    "[In]": ("APFVFJFRJDLVQX-UHFFFAOYSA-N", None, ""),
    "[Ir]": ("GKOZUEZYRPOHIO-UHFFFAOYSA-N", None, ""),
    "[K+]": ("NPYPAHLBTDXSSS-UHFFFAOYSA-N", None, ""),
    "[K]": ("ZLMJMSJWJFRBEC-UHFFFAOYSA-N", None, ""),
    "[KrH+]": ("YDDYRYFCLMHJOO-UHFFFAOYSA-N", None, ""),
    "[Kr]": ("DNNSSWSSYDEUBZ-UHFFFAOYSA-N", None, ""),
    "[La]": ("FZLIPJUXYLNCLC-UHFFFAOYSA-N", None, ""),
    "[Li+]": ("HBBGRARXTFLTSG-UHFFFAOYSA-N", None, ""),
    "[Li]": ("WHXSMMKQMYFTQS-UHFFFAOYSA-N", None, ""),
    "[Mg+2]": ("JLVVSXFLKOJNIY-UHFFFAOYSA-N", None, ""),
    "[Mg]": ("FYYHWMGAXLPEAU-UHFFFAOYSA-N", None, ""),
    "[Mn+2]": ("WAEMQWOKJMHJLA-UHFFFAOYSA-N", None, ""),
    "[Mn]": ("PWHULOQIROXLJO-UHFFFAOYSA-N", None, ""),
    "[Mo]": ("ZOKXTWBITQBERF-UHFFFAOYSA-N", None, ""),
    "[Na+]": ("FKNQFGJONOIPTF-UHFFFAOYSA-N", None, ""),
    "[Na]": ("KEAYESYHFKHZAL-UHFFFAOYSA-N", None, ""),
    "[Nb]": ("GUCVJGMIXFAOAE-UHFFFAOYSA-N", None, ""),
    "[NeH+]": ("QJGKDYDFCAGVLL-UHFFFAOYSA-N", None, ""),
    "[Ne]": ("GKAOGPIIYCISHV-UHFFFAOYSA-N", None, ""),
    "[Ni]": ("PXHVJJICTQNCMI-UHFFFAOYSA-N", None, ""),
    "[O-][Cl+3]([O-])([O-])O": ("VLTRZXGMWDSKGL-UHFFFAOYSA-N", None, ""),
    "[OH-]": ("XLYOFNOQVPJJNP-UHFFFAOYSA-M", None, ""),
    "[OH][Ca][OH]": ("AXCZMVOFGPJBDE-UHFFFAOYSA-L", None, ""),
    "[OH][Na]": ("HEMHJVSKTPXQMS-UHFFFAOYSA-M", None, ""),
    "[O]": ("QVGXLLKOCUKJST-UHFFFAOYSA-N", None, ""),
    "[O]=[Ba]": ("QVQLCTNNEUAWMS-UHFFFAOYSA-N", None, ""),
    "[O]=[Bi][O][Bi]=[O]": ("WMWLMWRWZQELOS-UHFFFAOYSA-N", None, ""),
    "[O]=[Cd]": ("CXKCTMHTOKXKQT-UHFFFAOYSA-N", None, ""),
    "[O]=[Ce]=[O]": ("CETPSERCERDGAM-UHFFFAOYSA-N", None, ""),
    "[O]=[Cr][O][Cr]=[O]": ("QDOXWKRWXJOMAK-UHFFFAOYSA-N", None, ""),
    "[O]=[Fe]": ("UQSXHKLRYXJYBZ-UHFFFAOYSA-N", None, ""),
    "[O]=[Ge]=[O]": ("YBMRDBCBODYGJE-UHFFFAOYSA-N", None, ""),
    "[O]=[Hf]=[O]": ("CJNBYAVZURUTKZ-UHFFFAOYSA-N", None, ""),
    "[O]=[Hg]": ("UKWHYYKOEPRTIC-UHFFFAOYSA-N", None, ""),
    "[O]=[Ir]=[O]": ("HTXDPTMKBJXEOW-UHFFFAOYSA-N", None, ""),
    "[O]=[La][O][La]=[O]": ("KTUFCUMIWABKDW-UHFFFAOYSA-N", None, ""),
    "[O]=[Mg]": ("CPLXHLVBOLITMK-UHFFFAOYSA-N", None, ""),
    "[O]=[Mo](=[O])=[O]": ("JKQOBWVOAYFWKG-UHFFFAOYSA-N", None, ""),
    "[O]=[Ni]": ("GNRSAWUEBMWBQH-UHFFFAOYSA-N", None, ""),
    "[O]=[Os](=[O])(=[O])=[O]": ("VUVGYHUDAICLFK-UHFFFAOYSA-N", None, ""),
    "[O]=[Pb]": ("YEXPOXQUZXUXJW-UHFFFAOYSA-N", None, ""),
    "[O]=[Pd]": ("HBEQXAKJSGXAIQ-UHFFFAOYSA-N", None, ""),
    "[O]=[Po]=[O]": ("VEGDJCLVAHXQEM-UHFFFAOYSA-N", None, ""),
    "[O]=[Pt]=[O]": ("YKIOKAURTKXMSB-UHFFFAOYSA-N", None, ""),
    "[O]=[Re](=[O])(=[O])[O][Re](=[O])(=[O])=[O]": ("NBGOSNNAAHDRLK-UHFFFAOYSA-N", None, ""),
    "[O]=[Rh][O][Rh]=[O]": ("YRUZFXVGBSPFRV-UHFFFAOYSA-N", None, ""),
    "[O]=[Ru]=[O]": ("WOCIAKWEIIZHES-UHFFFAOYSA-N", None, ""),
    "[O]=[Sb][O][Sb]=[O]": ("ADCOVFLJGNWWNZ-UHFFFAOYSA-N", None, ""),
    "[O]=[Sc][O][Sc]=[O]": ("HYXGAEYDKFCVMU-UHFFFAOYSA-N", None, ""),
    "[O]=[Sn]=[O]": ("XOLBLPGZBRYERU-UHFFFAOYSA-N", None, ""),
    "[O]=[Sr]": ("UFQXGXDIJMBKTC-UHFFFAOYSA-N", None, ""),
    "[O]=[Tc](=[O])(=[O])[O][Tc](=[O])(=[O])=[O]": ("CGTJOTIUFFHNRD-UHFFFAOYSA-N", None, ""),
    "[O]=[Th]=[O]": ("ZCUFMDLYAMJYST-UHFFFAOYSA-N", None, ""),
    "[O]=[Ti]=[O]": ("GWEVSGVZZGPLCZ-UHFFFAOYSA-N", None, ""),
    "[O]=[W](=[O])=[O]": ("ZNOKGRXACCSDPY-UHFFFAOYSA-N", None, ""),
    "[O]=[Y][O][Y]=[O]": ("SIWVEOZUMHYXCS-UHFFFAOYSA-N", None, ""),
    "[O]=[Zn]": ("XLOMVQKBTHCTTD-UHFFFAOYSA-N", None, ""),
    "[O]=[Zr]=[O]": ("MCMNRKCIXSYSNV-UHFFFAOYSA-N", None, ""),
    "[Os]": ("SYQBFIAQOQZEGI-UHFFFAOYSA-N", None, ""),
    "[Pa]": ("XLROVYAPLOFLNU-UHFFFAOYSA-N", None, ""),
    "[Pb]": ("WABPQHHGFIMREM-UHFFFAOYSA-N", None, ""),
    "[Pd]": ("KDLHZDBZIXYQEI-UHFFFAOYSA-N", None, ""),
    "[Pm+3]": ("RCXIBNONHWKQJO-UHFFFAOYSA-N", None, ""),
    "[Pm]": ("VQMWBBYLQSCNPO-UHFFFAOYSA-N", None, ""),
    "[Po]": ("HZEBHPIOVYHPMT-UHFFFAOYSA-N", None, ""),
    "[Pr+3]": ("WCWKKSOQLQEJTE-UHFFFAOYSA-N", None, ""),
    "[Pr]": ("PUDIUYLPXJFUGB-UHFFFAOYSA-N", None, ""),
    "[Pt]": ("BASFCYQUMIYNBI-UHFFFAOYSA-N", None, ""),
    "[Ra+2]": ("PZDJSXWIQXZUBJ-UHFFFAOYSA-N", None, ""),
    "[Ra]": ("HCWPIIXVSYCSAN-UHFFFAOYSA-N", None, ""),
    "[Rb+]": ("NCCSSGKUIKYAJD-UHFFFAOYSA-N", None, ""),
    "[Rb]": ("IGLNJRXAVVLDKE-UHFFFAOYSA-N", None, ""),
    "[Re]": ("WUAPFZMCVAUBPE-UHFFFAOYSA-N", None, ""),
    "[Rh]": ("MHOVAHRLVXNVSD-UHFFFAOYSA-N", None, ""),
    "[RnH+]": ("NLRFGRKGSVHJOG-UHFFFAOYSA-N", None, ""),
    "[Rn]": ("SYUHGPGVQRZVTB-UHFFFAOYSA-N", None, ""),
    "[Ru]": ("KJTLSVCANCCWHF-UHFFFAOYSA-N", None, ""),
    "[S]": ("NINIDFKCEFEMDL-UHFFFAOYSA-N", None, ""),
    "[S]=[Hg]": ("QXKXDIKCIPXUPL-UHFFFAOYSA-N", None, ""),
    "[Sb]": ("WATWJIUSRGPENY-UHFFFAOYSA-N", None, ""),
    "[Sc]": ("SIXSYDAISGFNSX-UHFFFAOYSA-N", None, ""),
    "[Se]": ("BUGBHKTXTAQXES-UHFFFAOYSA-N", None, ""),
    "[Sn]": ("ATJFFYVFTNAWJD-UHFFFAOYSA-N", None, ""),
    "[Sr+2]": ("PWYYWQHXAPXYMF-UHFFFAOYSA-N", None, ""),
    "[Sr]": ("CIOAGBVUUVVLOB-UHFFFAOYSA-N", None, ""),
    "[Ta]": ("GUVRBAGPIYLISA-UHFFFAOYSA-N", None, ""),
    "[Tb+3]": ("HKCRVXUAKWXBLE-UHFFFAOYSA-N", None, ""),
    "[Tb]": ("GZCRRIHWUXGPOV-UHFFFAOYSA-N", None, ""),
    "[Tc]": ("GKLVYJBZJHMRIY-UHFFFAOYSA-N", None, ""),
    "[Te]": ("PORWMNRCUJJQNO-UHFFFAOYSA-N", None, ""),
    "[Th]": ("ZSLUVFAKFWKJRC-UHFFFAOYSA-N", None, ""),
    "[Ti]": ("RTAQQCXQSZGOHL-UHFFFAOYSA-N", None, ""),
    "[Tl+]": ("ZLUSCZLCHQSJRU-UHFFFAOYSA-N", None, ""),
    "[Tl]": ("BKVIYDNLLOSFOA-UHFFFAOYSA-N", None, ""),
    "[Tl][O][Tl]": ("KFAIYPBIFILLEZ-UHFFFAOYSA-N", None, ""),
    "[U]": ("JFALSRSLKYAFGM-UHFFFAOYSA-N", None, ""),
    "[V+2]": ("BLSRSXLJVJVBIK-UHFFFAOYSA-N", None, ""),
    "[V]": ("LEONUFNNVUYDNQ-UHFFFAOYSA-N", None, ""),
    "[W]": ("WFKWXMTUELFFGS-UHFFFAOYSA-N", None, ""),
    "[Xe]": ("FHNFHKCVQCLJFQ-UHFFFAOYSA-N", None, ""),
    "[Y]": ("VWQVUPCCIRVNHF-UHFFFAOYSA-N", None, ""),
    "[Zn+2]": ("PTFCDOFLOPIGGS-UHFFFAOYSA-N", None, ""),
    "[Zn]": ("HCHKCACWOHOZIP-UHFFFAOYSA-N", None, ""),
    "[Zr]": ("QCWXUUIWCKQGHC-UHFFFAOYSA-N", None, ""),
    "c1ccc(-c2ccccc2)cc1": ("ZUOUZKKEUPVFJK-UHFFFAOYSA-N", None, ""),
    "c1ccccc1": ("UHOVQNZJYSORNB-UHFFFAOYSA-N", None, ""),
}
