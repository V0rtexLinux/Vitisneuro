import random
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature, FeatureLocation
from Bio import SeqIO

# COBRApy - modelagem metabólica baseada em restrições
try:
    from cobra import Model, Reaction, Metabolite
    from cobra.io import write_sbml_model
    COBRA_AVAILABLE = True
except ImportError:
    COBRA_AVAILABLE = False
    print("⚠️  COBRApy não encontrado. Instale com: pip install cobra")

class VitisneuroEngine:
    """
    Engine unificada do sistema Vitisneuro Phagochimeris.
    Agora com integração ao COBRApy para modelagem metabólica.
    """
    def __init__(self):
        # Banco de proteínas completo com sequências REAIS
        self.prot_db = {
            "Vinha_Cortex": "MEDSSLSSGVDVDKGFAIAFVVLLFLFLIVMIFRCAKLVKNPYKASSTTTEPSLS",
            "Vinha_Camuflagem": (
                "MNRYLNRQRLYNMYRNKYRGVMEPMSRMTMDFQGRYMDSQGRMVDPRYYDYYGRMHDHDRYYGRSMFNQ"
                "GHSMDSQRYGGWMDNPERYMDMSGYQMDMQGRWMDAQGRFNNPFGQMWHGRQGHYPGYMSSHSMYGRNM"
                "YNPYHSHYASRHFDSPERWMDMSGYQMDMQGRWMDNYGRYVNPFNHHMYGRNMCYPYGNHYYNRHMEHP"
                "ERYMDMSGYQMDMQGRWMDTHGRHCNPFGQMWHNRHGYYPGHPHGRNMFQPERWMDMSGYQMDMQGRWM"
                "DNYGRYVNPFSHNYGRHMNYPGGHYNYHHGRYMNHPERHMDMSSYQMDMHGRWMDNQGRYIDNFDRNYY"
                "DYHMY"
            ),
            "Neuro_Dopamine": (
                "MRTLNTSAMDGTGLVVERDFSVRILTACFLSLLILSTLLGNTLVCAAVIRFRHLRSKVTNFFVISLAVS"
                "DLLVAVLVMPWKAVAEIAGFWPFGSFCNIWVAFDIMCSTASILNLCVISVDRYWAISSPFRYERKMTPK"
                "AAFILISVAWTLSVLISFIPVQLSWHKAKPTSPSDGNATSLETIDNCDSSLSRTYAISSSVISFYIPVA"
                "IMIVTYTRIYRIAQKQIRRIAALERAAVHAKNCQTTTGNGKPVECSQPESSFKMSFKRETKVLKTLSVI"
                "MGVFVCCWLPFFILNCILPFCGSGETQPFCIDSNTFDVFVWFGWANSSLNPIIYAFNADFRKAFSTLLG"
                "CYRLCPATNNAIETVSINNNGAAMFSSHHEPRGSISKECNLVYLIPHAVGSSEDLKKEEAAGIARPLEK"
                "LSPALSVILDYDTDVSLEKIQPITQNGQHPT"
            ),
            "Neuro_Wipeout": (
                "MAEHGESSEDRISEIDYEFLPELSALLGVDAVQLAKSQEEEEHKERMKMKKGFNSQMRSEAKRLKTFETY"
                "DTFRSWTPQEMAAAGFYHTGVKLGVQCFCCSLILFGNSLRKLPIERHKKLRPECEFLQGKDVGNIGKYD"
                "IRVKSPEKMLRGGKARYHEEEARLESFEDWPFYAHGTSPRVLSAAGFVFTGKRDTVQCFSCGGSLGNWE"
                "EGDDPWKEHAKWFPKCEFLQSKKSSEEIAQYIQGYEGFVHVTGEHFVNSWVRRELPMVSAYCNDSVFAN"
                "EELRMDTFKDWPHESPVAVDALVRAGLFYTGKKGIVQCFSCGGCMEKCTEGDDPIQEHNKFFPNCVFLQ"
                "TPKSSAEVIPALQSHCALPEAMETTSESNHDDPAAVHSTVVGLGRSEAQWFQEARSLSEQLRDNYTKAT"
                "FRHMN"
            ),
            "Bombinha_Motor": (
                "MSEPGGGGGEDGSAGLEVSAVQNVADVSVLQKHLRKLVPLLLEDGGEAPAALEAALEEKSA"
                "LEQMRKFLSDPQVHTVLVERSTLKEDVGDEGEEEKEFISYNINIDIHYGVKSNSLAFIKRT"
                "PVIDADKPVSSQLRVLTLSEDSPYETLHSFISNAVAPFFKSYIRESGKADRDGDKMAPSVE"
                "KKIAELEMGLLHLQQNIEIPEISLPIHPMITNVAKQCYERGEKPKVTDFGDKVEDPTFLNQ"
                "LQSGVNRWIREIQKVTKLDRDPASGTALQEISFWLNLERALYRIQEKRESPEVLLTLDILK"
                "HGKRFHATVSFDTDTGLKQALETVNDYNPLMKDFPLNDLLSATELDKIRQALVAIFTHLRK"
                "IRNTKYPIQRALRLVEAISRDLSSQLLKVLGTRKLMHVAYEEFEKVMVACFEVFQTWDDEY"
                "EKLQVLLRDIVKRKREENLKMVWRINPAHRKLQARLDQMRKFRRQHEQLRAVIVRVLRPQV"
                "TAVAQQNQGEVPEPQDMKVAEVLFDAADANAIEEVNLAYENVKEVDGLDVSKEGTEAWEAA"
                "MKRYDERIDRVETRITARLRDQLGTAKNANEMFRIFSRFNALFVRPHIRGAIREYQTQLIQ"
                "RVKDDIESLHDKFKVQYPQSQACKMSHVRDLPPVSGSIIWAKQIDRQLTAYMKRVEDVLGK"
                "GWENHVEGQKLKQDGDSFRMKLNTQEIFDDWARKVQQRNLGVSGRIFTIE"
            ),
            "Estomato_Vapor": (
                "MASEIKKKLFWRAVVAEFLAMTLFVFISIGSALGFNYPLERNQTLVQDNVKVSLAFGLSI"
                "ATLAQSVGHISGAHLNPAVTLGLLLSCQISILRAVMYIIAQCVGAIVASAILSGITSSLL"
                "ENSLGRNDLARGVNSGQGLGIEIIGTLQLVLCVLATTDRRRRDLGGSAPLAIGLSVALGH"
                "LLAIDYTGCGINPARSFGSAVLTRNFSNHWIFWVGPFIGSALAVLIYDFILAPRSSDFTD"
                "RMKVWTSGQVEEYDLDADDINSRVEMKPK"
            ),
            "Adesao_Concreto": (
                "MLRGPGPGLLLLAVQCLGTAVPSTGASKSKRQAQQMVQPQSPVAVSQSKPGCYDNGKHYQ"
                "INQQWERTYLGNALVCTCYGGSRGFNCESKPEAEETCFDKYTGNTYRVGDTYERPKDSMI"
                "WDCTCIGAGRGRISCTIANRCHEGGQSYKIGDTWRRPHETGGYMLECVCLGNGKGEWTCK"
                "PIAEKCFDHAAGTSYVVGETWEKPYQGWMMVDCTCLGEGSGRITCTSRNRCNDQDTRTSY"
                "RIGDTWSKKDNRGNLLQCICTGNGRGEWKCERHTSVQTTSSGSGPFTDVRAAVYQPQPHP"
                "QPPPYGHCVTDSGVVYSVGMQWLKTQGNKQMLCTCLGNGVSCQETAVTQTYGGNSNGEPC"
                "VLPFTYNGRTFYSCTTEGRQDGHLWCSTTSNYEQDQKYSFCTDHTVLVQTRGGNSNGALC"
                "HFPFLYNNHNYTDCTSEGRRDNMKWCGTTQNYDADQKFGFCPMAAHEEICTTNEGVMYRI"
                "GDQWDKQHDMGHMMRCTCVGNGRGEWTCIAYSQLRDQCIVDDITYNVNDTFHKRHEEGHM"
                "LNCTCFGQGRGRWKCDPVDQCQDSETGTFYQIGDSWEKYVHGVRYQCYCYGRGIGEWHCQ"
                "PLQTYPSSSGPVEVFITETPSQPNSHPIQWNAPQPSHISKYILRWRPKNSVGRWKEATIP"
                "GHLNSYTIKGLKPGVVYEGQLISIQQYGHQEVTRFDFTTTSTSTPVTSNTVTGETTPFSP"
                "LVATSESVTEITASSFVVSWVSASDTVSGFRVEYELSEEGDEPQYLDLPSTATSVNIPDL"
                "LPGRKYIVNVYQISEDGEQSLILSTSQTTAPDAPPDTTVDQVDDTSIVVRWSRPQAPITG"
                "YRIVYSPSVEGSSTELNLPETANSVTLSDLQPGVQYNITIYAVEENQESTPVVIQQETTG"
                "TPRSDTVPSPRDLQFVEVTDVKVTIMWTPPESAVTGYRVDVIPVNLPGEHGQRLPISRNT"
                "FAEVTGLSPGVTYYFKVFAVSHGRESKPLTAQQTTKLDAPTNLQFVNETDSTVLVRWTPP"
                "RAQITGYRLTVGLTRRGQPRQYNVGPSVSKYPLRNLQPASEYTVSLVAIKGNQESPKATG"
                "VFTTLQPGSSIPPYNTEVTETTIVITWTPAPRIGFKLGVRPSQGGEAPREVTSDSGSIVV"
                "SGLTPGVEYVYTIQVLRDGQERDAPIVNKVVTPLSPPTNLHLEANPDTGVLTVSWERSTT"
                "PDITGYRITTTPTNGQQGNSLEEVVHADQSSCTFDNLSPGLEYNVSVYTVKDDKESVPIS"
                "DTIIPEVPQLTDLSFVDITDSSIGLRWTPLNSSTIIGYRITVVAAGEGIPIFEDFVDSSV"
                "GYYTVTGLEPGIDYDISVITLINGGESAPTTLTQQTAVPPPTDLRFTNIGPDTMRVTWAP"
                "PPSIDLTNFLVRYSPVKNEEDVAELSISPSDNAVVLTNLLPGTEYVVSVSSVYEQHESTP"
                "LRGRQKTGLDSPTGIDFSDITANSFTVHWIAPRATITGYRIRHHPEHFSGRPREDRVPHS"
                "RNSITLTNLTPGTEYVVSIVALNGREESPLLIGQQSTVSDVPRDLEVVAATPTSLLISWD"
                "APAVTVRYYRITYGETGGNSPVQEFTVPGSKSTATISGLKPGVDYTITVYAVTGRGDSPA"
                "SSKPISINYRTEIDKPSQMQVTDVQDNSISVKWLPSSSPVTGYRVTTTPKNGPGPTKTKT"
                "AGPDQTEMTIEGLQPTVEYVVSVYAQNPSGESQPLVQTAVTNIDRPKGLAFTDVDVDSIK"
                "IAWESPQGQVSRYRVTYSSPEDGIHELFPAPDGEEDTAELQGLRPGSEYTVSVVALHDDM"
                "ESQPLIGTQSTAIPAPTDLKFTQVTPTSLSAQWTPPNVQLTGYRVRVTPKEKTGPMKEIN"
                "LAPDSSSVVVSGLMVATKYEVSVYALKDTLTSRPAQGVVTTLENVSPPRRARVTDATETT"
                "ITISWRTKTETITGFQVDAVPANGQTPIQRTIKPDVRSYTITGLQPGTDYKIYLYTLNDN"
                "ARSSPVVIDASTAIDAPSNLRFLATTPNSLLVSWQPPRARITGYIIKYEKPGSPPREVVP"
                "RPRPGVTEATITGLEPGTEYTIYVIALKNNQKSEPLIGRKKTDELPQLVTLPHPNLHGPE"
                "ILDVPSTVQKTPFVTHPGYDTGNGIQLPGTSGQQPSVGQQMIFEEHGFRRTTPPTTATPI"
                "RHRPRPYPPNVGEEIQIGHIPREDVDYHLYPHGPGLNPNASTGQEALSQTTISWAPFQDT"
                "SEYIISCHPVGTDEEPLQFRVPGTSTSATLTGLTRGATYNVIVEALKDQQRHKVREEVVT"
                "VGNSVNEGLNQPTDDSCFDPYTVSHYAVGDEWERMSESGFKLLCQCLGFGSGHFRCDSSR"
                "WCHDNGVNYKIGEKWDRQGENGQMMSCTCLGNGKGEFKCDPHEATCYDDGKTYHVGEQWQ"
                "KEYLGAICSCTCFGGQRGWRCDNCRRPGGEPSPEGTTGQSYNQYSQRYHQRTNTNVNCPI"
                "ECFMPLDVQADREDSRE"
            ),
            "Sensor_Osmotico": (
                "MRRLRFSPRSSFARTLLLIVTLLFASLVTTYLVVLNFAILPSLQQFNKVLAYEVRMLMTD"
                "KLQLEDGTQLVVPPAFRREIYRELGISLYSNEAAEEAGLRWAQHYEFLSHQMAQQLGGPT"
                "EVRVEVNKSSPVVWLKTWLSPNIWVRVPLTEIHQGDFSPLFRYTLAIMLLAIGGAWLFIR"
                "IQNRPLVDLEHAALQVGKGIIPPPLREYGASEVRSVTRAFNHMAAGVKQLADDRTLLMAG"
                "VSHDLRTPLTRIRLATEMMSEQDGYLAESINKDIEECNAIIEQFIDYLRTGQEMPMEMAD"
                "LNAVLGEVIAAESGYEREIETALYPGSIEVKMHPLSIKRAVANMVVNAARYGNGWIKVSS"
                "GTEPNRAWFQVEDDGPGIAPEQRKHLFQPFVRGDSARTISGTGLGLAIVQRIVDNHNGML"
                "ELGTSERGGLSIRAWLPVPVTRAQGTTKEG"
            ),
            "Viral_Integrase": "MGARASVLSGGELDKWEKIRLRPGGKKQYKLKHIVWASRELERFAVNPGLLETSEGCRQILGQLQPSLQTGSEELRSLYNTIAVLYCVHQRIDVKDTKEALDKIEEEQNKSKKKAQQAAADTGNNSQVSQNYPIVQNLQGQMVHQAISPRTLNAWVKVVEEKAFSPEVIPMFSALSEGATPQDLNTMLNTVGGHQAAMQMLKETINEEAAEWDRLHPVHAGPIAPGQMREPRGSDIAGTTSTLQEQIGWMTHNPPIPVGEIYKRWIILGLNKIVRMYSPTSILDIRQGPKEPFRDYVDRFYKTLRAEQASQEVKNWMTETLLVQNANPDCKTILKALGPGATLEEMMTACQGVGGPGHKARVLAEAMSQVTNPATIMIQKGNFRNQRKTVKCFNCGKEGHIAKNCRAPRKKGCWKCGKEGHQMKDCTERQANFLREDLAFPQGKAREFSSEQTRANSPTRRELQVWGRDNNSLSEAGADRQGTVSFSFPQITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMNLPGRWKPKMIGGIGGFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNFPISPIETVPVKLKPGMDGPKVKQWPLTEEKIKALVEICTEMEKEGKISKIGPENPYNTPVFAIKKKDSTKWRKLVDFRELNKRTQDFWEVQLGIPHPAGLKQKKSVTVLDVGDAYFSVPLDKDFRKYTAFTIPSINNETPGIRYQYNVLPQGWKGSPAIFQCSMTKILEPFRKQNPDIVIYQYMDDLYVGSDLEIGQHRTKIEELRQHLLRWGFTTPDKKHQKEPPFLWMGYELHPDKWTVQPIVLPEKDSWTVNDIQKLVGKLNWASQIYAGIKVRQLCKLLRGTKALTEVVPLTEEAELELAENREILKEPVHGVYYDPSKDLIAEIQKQGQGQWTYQIYQEPFKNLKTGKYARMKGAHTNDVKQLTEAVQKIATESIVIWGKTPKFKLPIQKETWEAWWTEYWQATWIPEWEFVNTPPLVKLWYQLEKEPIIGAETFYVDGAANRETKLGKAGYVTDRGRQKVVPLTDTTNQKTELQAIHLALQDSGLEVNIVTDSQYALGIIQAQPDKSESELVSQIIEQLIKKEKVYLAWVPAHKGIGGNEQVDGLVSAGIRKVLFLDGIDKAQEEHEKYHSNWRAMASDFNLPPVVAKEIVASCDKCQLKGEAMHGQVDCSPGIWQLDCTHLEGKVILVAVHVASGYIEAEVIPAETGQETAYFLLKLAGRWPVKTVHTDNGSNFTSTTVKAACWWAGIKQEFGIPYNPQSQGVIESMNKELKKIIGQVRDQAEHLKTAVQMAVFIHNFKRKGGIGGYSAGERIVDIIATDIQTKELQKQITKIQNFRVYYRDSRDPVWKGPAKLLWKGEGAVVIQDNSDIKVVPRRKAKIIRDYGKQMAGDDCVASRQDED",
            "Reverse_Transcriptase": "MGARASVLSGGELDRWEKIRLRPGGKKKYKLKHIVWASRELERFAVNPGLLETSEGCRQILGQLQPSLQTGSEELRSLYNTVATLYCVHQRIEIKDTKEALDKIEEEQNKSKKKAQQAAADTGHSSQVSQNYPIVQNIQGQMVHQAISPRTLNAWVKVVEEKAFSPEVIPMFSALSEGATPQDLNTMLNTVGGHQAAMQMLKETINEEAAEWDRVHPVHAGPIAPGQMREPRGSDIAGTTSTLQEQIGWMTNNPPIPVGEIYKRWIILGLNKIVRMYSPTSILDIRQGPKEPFRDYVDRFYKTLRAEQASQEVKNWMTETLLVQNANPDCKTILKALGPAATLEEMMTACQGVGGPGHKARVLAEAMSQVTNTATIMMQRGNFRNQRKMVKCFNCGKEGHTARNCRAPRKKGCWKCGKEGHQMKDCTERQANFLREDLAFLQGKAREFSSEQTRANSPTISSEQTRANSPTRRELQVWGRDNNSPSEAGADRQGTVSFNFPQITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGIGGFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNFPISPIETVPVKLKPGMDGPKVKQWPLTEEKIKALVEICTEMEKEGKISKIGPENPYNTPVFAIKKKDSTKWRKLVDFRELNKRTQDFWEVQLGIPHPAGLKKKKSVTVLDVGDAYFSVPLDEDFRKYTAFTIPSINNETPGIRYQYNVLPQGWKGSPAIFQSSMTKILEPFKKQNPDIVIYQYMDDLYVGSDLEIGQHRTKIEELRQHLLRWGLTTPDKKHQKEPPFLWMGYELHPDKWTVQPIVLPEKDSWTVNDIQKLVGKLNWASQIYPGIKVRQLCKLLRGTKALTEVIPLTEEAELELAENREILKEPVHGVYYDPSKDLIAEIQKQGQGQWTYQIYQEPFKNLKTGKYARMRGAHTNDVKQLTEAVQKITTESIVIWGKTPKFKLPIQKETWETWWTEYWQATWIPEWEFVNTPPLVKLWYQLEKEPIVGAETFYVDGAANRETKLGKAGYVTNKGRQKVVPLTNTTNQKTELQAIYLALQDSGLEVNIVTDSQYALGIIQAQPDKSESELVNQIIEQLIKKEKVYLAWVPAHKGIGGNEQVDKLVSAGIRKILFLDGIDKAQDEHEKYHSNWRAMASDFNLPPVVAKEIVASCDKCQLKGEAMHGQVDCSPGIWQLDCTHLEGKVILVAVHVASGYIEAEVIPAETGQETAYFLLKLAGRWPVKTIHTDNGSNFTSATVKAACWWAGIKQEFGIPYNPQSQGVVESMNKELKKIIGQVRDQAEHLKTAVQMAVFIHNFKRKGGIGGYSAGERIVDIIATDIQTKELQKQITKIQNFRVYYRDSRNPLWKGPAKLLWKGEGAVVIQDNSDIKVVPRRKAKIIRDYGKQMAGDDCVASRQDED",
            "Morfogenese_Vinha": (
                "MVVSRNGYLNREEMTENAEYILGYLLNRGWTREAICGMLGNMETESTINPGIWQNLDAGN"
                "TRLGFGLVQWTPATKYLNWANQRNLSPPAMDSNLQRILWEVSNNVQWIHPSMSFRQFTRL"
                "TNSPEECARLFLRHYERPANPNQPNRARQARYWFNNLSGEGGGIGDCVQVAQFPMDYIFV"
                "TQGEDGGFSHSGTLAMDFVGKTSHYPYYAPFDCECIQRNDAEAILTFKSVNPVLCADNTV"
                "RQIVFRNIHDDDLLFNVGDKLHKGQLMGRTGNSGNSSGEHWHLDVWEGETFTRTNPLHIY"
                "DVFSTCGVEIANSGGYPWVCLDVEDCGNHGGGADRNKEKDLIHLLLSDALNGWKW"
            ),
            "Lise_Celular_Saida": (
                "MKLFVFALLLTLPVVFAKLVNGKLYYENKYGTYSLNWVTSYGFDLTFDLKTYGELGKLYG"
                "KKLYYENKYGTYSLNWVTSYGFDLTFDLKTYGELGKLYGKKLYYENKYGTYSLNWVTSYG"
                "FDLTFDLKTYGELGKLYGKKLYYENKYGTYSLNWVTSYGFDLTFDLKTYGELGKLYGKKL"
                "YYENKYGTYSLNWVTSYGFDLTFDLKTYGELGKLYGKKLYYENKYGTYSLNWVTSYGFDL"
                "TFDLKTYGELGKLYGKKLYYENKYGTYSLNWVTSYGFDLTFDLKTYGELGKLYGKKLYYE"
                "NKYGTYSLNWVTSYGFDLTFDLKTYGELGKLYGKKLYYENKYGTYSLNWVTSYGFDLTFD"
                "LKTYGELGK"
            ),
            "Esporo_Infeccioso": "MFC0274073",
            "CRISPR_Cas9_Cutter": (
                "MDKKYSIGLDIGTNSVGWAVITDEYKVPSKKFKVLGNTDRHSIKKNLIGALLFDSGETAEATRLKRTARRRYTRRKNRICYLQEIFSNEMAKVDDSFFHRLEESFLVEEDKKHERHPIFGNIVDEVAYHEKYPTIYHLRKKLVDSTDKADLRLIYLALAHMIKFRGHFLIEGDLNPDNSDVDKLFIQLVQTYNQLFEENPINASGVDAKAILSARLSKSRRLENLIAQLPGEKKNGLFGNLIALSLGLTPNFKSNFDLAEDAKLQLSKDTYDDDLDNLLAQIGDQYADLFLAAKNLSDAILLSDILRVNTEITKAPLSASMIKRYDEHHQDLTLLKALVRQQLPEKYKEIFFDQSKNGYAGYIDGGASQEEFYKFIKPILEKMDGTEELLVKLNREDLLRKQRTFDNGSIPHQIHLGELHAILRRQEDFYPFLKDNREKIEKILTFRIPYYVGPLARGNSRFAWMTRKSEETITPWNFEEVVDKGASAQSFIERMTNFDKNLPNEKVLPKHSLLYEYFTVYNELTKVKYVTEGMRKPAFLSGEQKKAIVDLLFKTNRKVTVKQLKEDYFKKIECFDSVEISGVEDRFNASLGTYHDLLKIIKDKDFLDNEENEDILEDIVLTLTLFEDREMIEERLKTYAHLFDDKVMKQLKRRRYTGWGRLSRKLINGIRDKQSGKTILDFLKSDGFANRNFMQLIHDDSLTFKEDIQKAQVSGQGDSLHEHIANLAGSPAIKKGILQTVKVVDELVKVMGRHKPENIVIEMARENQTTQKGQKNSRERMKRIEEGIKELGSQILKEHPVENTQLQNEKLYLYYLQNGRDMYVDQELDINRLSDYDVDHIVPQSFLKDDSIDNKVLTRSDKNRGKSDNVPSEEVVKKMKNYWRQLLNAKLITQRKFDNLTKAERGGLSELDKAGFIKRQLVETRQITKHVAQILDSRMNTKYDENDKLIREVKVITLKSKLVSDFRKDFQFYKVREINNYHHAHDAYLNAVVGTALIKKYPKLESEFVYGDYKVYDVRKMIAKSEQEIGKATAKYFFYSNIMNFFKTEITLANGEIRKRPLIETNGETGEIVWDKGRDFATVRKVLSMPQVNIVKKTEVQTGGFSKESILPKRNSDKLIARKKDWDPKKYGGFDSPTVAYSVLVVAKVEKGKSKKLKSVKELLGITIMERSSFEKNPIDFLEAKGYKEVKKDLIIKLPKYSLFELENGRKRMLASAGELQKGNELALPSKYVNFLYLASHYEKLKGSPEDNEQKQLFVEQHKHYLDEIIEQISEFSKRVILADANLDKVLSAYNKHRDKPIREQAENIIHLFTLTNLGAPAAFKYFDTTIDRKRYTSTKEVLDATLIHQSITGLYETRIDLSQLGGDG"
            ),
            "DNA_Ligase_K": (
                "MESIEQQLTELRTTLRHHEYLYHVMDAPEIPDAEYDRLMRELRELETKHPELITPDSPTQ"
                "RVGAAPLAAFSQIRHEVPMLSLDNVFDEESFLAFNKRVQDRLKNNEKVTWCCELKLDGLA"
                "VSILYENGVLVSAATRGDGTTGEDITSNVRTIRAIPLKLHGENIPARLEVRGEVFLPQAG"
                "FEKINEDARRTGGKVFANPRNAAAGSLRQLDPRITAKRPLTFFCYGVGVLEGGELPDTHL"
                "GRLLQFKKWGLPVSDRVTLCESAEEVLAFYHKVEEDRPTLGFDIDGVVIKVNSLAQQEQL"
                "GFVARAPRWAVAFKFPAQEQMTFVRDVEFQVGRTGAITPVARLEPVHVAGVLVSNATLHN"
                "ADEIERLGLRIGDKVVIRRAGDVIPQVVNVVLSERPEDTREVVFPTHCPVCGSDVERVEG"
                "EAVARCTGGLICGAQRKESLKHFVSRRAMDVDGMGDKIIDQLVEKEYVHTPADLFKLTAG"
                "KLTGLERMGPKSAQNVVNALEKAKETTFARFLYALGIREVGEATAAGLAAYFGTLEALEA"
                "ASIEELQKVPDVGIVVASHVHNFFAEESNRNVISELLAEGVHWPAPIVINAEEIDSPFAG"
                "KTVVLTGSLSQMSRDDAKARLVELGAKVAGSVSKKTDLVIAGEAAGSKLAKAQELGIEVI"
                "DEAEMLRLLGS"
            )
        }

        self.karyotype = {
            "CHR_1_BASE": {"size_mb": 2.1, "genes": ["Vinha_Cortex", "Vinha_Camuflagem"]},
            "CHR_2_NEURO": {"size_mb": 1.8, "genes": ["Neuro_Dopamine", "Neuro_Wipeout"]},
            "CHR_3_MOTOR": {"size_mb": 2.5, "genes": ["Bombinha_Motor", "Estomato_Vapor"]},
            "CHR_4_ESTRUTURA": {"size_mb": 1.2, "genes": ["Adesao_Concreto", "Sensor_Osmotico"]},
            "CHR_5_VETOR": {"size_mb": 0.9, "genes": ["Viral_Integrase", "Reverse_Transcriptase"]},
            "CHR_INFECCAO_E_SAIDA": {"size_mb": 1.5, "genes": ["Morfogenese_Vinha", "Lise_Celular_Saida", "Esporo_Infeccioso"]},
            "CHR_INJETOR_TOOLKIT": {"size_mb": 0.5, "genes": ["CRISPR_Cas9_Cutter", "DNA_Ligase_K"]}
        }

        self.codon_table = {
            "M":"ATG", "A":"GCC", "S":"TCC", "E":"GAG", "F":"TTC", "V":"GTT",
            "L":"CTG", "G":"GGC", "R":"AGA", "K":"AAG", "T":"ACC", "W":"TGG",
            "Y":"TAC", "C":"TGC", "D":"GAC", "N":"AAC", "Q":"CAG", "H":"CAC",
            "I":"ATC", "P":"CCG", "U":"TGA", "_":"TAA"
        }
        self.telomere = "TTAGGG" * 100

    STOP_CODONS = {"TAA", "TAG", "TGA"}
    VALID_AA = set("ACDEFGHIKLMNPQRSTVWY")
    OLIGO_LEN = 20

    def get_clean_protein(self, name):
        """Retorna a sequência de aminoácidos limpa (apenas AA canônicos)."""
        raw = self.prot_db[name]
        return "".join(
            aa for aa in raw
            if aa in self.VALID_AA
        )

    def encode_to_dna(self, protein_seq):
        """
        Converte sequência de AA para DNA.
        Verifica SOMENTE nas fronteiras de códon (a cada 3 bases),
        evitando falsos stop codons que cruzam fronteiras.
        """
        codons = []
        for aa in protein_seq:
            codon = self.codon_table.get(aa, "GCC")
            # Garante que o próprio códon não é stop
            if codon in self.STOP_CODONS:
                codon = "GCC"
            codons.append(codon)
        # Verificação final: percorre SOMENTE nas posições múltiplas de 3
        verified = []
        for codon in codons:
            verified.append("GCC" if codon in self.STOP_CODONS else codon)
        return "".join(verified)

    def dna_to_rna(self, dna_seq):
        """Transcreve DNA para RNA (T → U)."""
        return dna_seq.replace("T", "U")

    def generate_oligo(self, dna_seq, gene_name):
        """
        Gera par de oligos (forward/reverse primer 20-mer) a partir do CDS.
        Forward: primeiros OLIGO_LEN bases do CDS.
        Reverse: complemento reverso dos últimos OLIGO_LEN bases do CDS.
        """
        fwd = dna_seq[:self.OLIGO_LEN] if len(dna_seq) >= self.OLIGO_LEN else dna_seq
        rev_region = dna_seq[-self.OLIGO_LEN:] if len(dna_seq) >= self.OLIGO_LEN else dna_seq
        complement = str.maketrans("ATGC", "TACG")
        rev = rev_region.translate(complement)[::-1]
        return {
            "gene": gene_name,
            "forward": fwd,
            "reverse": rev,
        }

    def sanitize_and_translate(self, name):
        """Interface de compatibilidade: retorna DNA estável sem stop codons internos."""
        protein = self.get_clean_protein(name)
        return self.encode_to_dna(protein)

    def synthesize_pro_chromosome(self, chr_name, cfg):
        print(f"Sintetizando {chr_name} (Líquido Phagochimeris)...")
        target_bp = int(cfg["size_mb"] * 1_000_000)
        full_seq = self.telomere
        features = []
        for gene_name in cfg["genes"]:
            protein_seq = self.get_clean_protein(gene_name)
            gene_dna = self.encode_to_dna(protein_seq)
            start_pos = len(full_seq)
            full_seq += gene_dna
            end_pos = len(full_seq)
            f_type = "CDS"
            feature = SeqFeature(
                FeatureLocation(start_pos, end_pos),
                type=f_type,
                qualifiers={
                    "gene": [gene_name],
                    "product": [f"Vitisneuro System: {gene_name}"],
                    "note": [f"Material Genético Ativo no Líquido ({chr_name})"],
                    "codon_start": [1],
                    "transl_table": [1],
                    "translation": [protein_seq],
                }
            )
            features.append(feature)
        # Preenche com sequência intergênica neutra (sem stop codons)
        padding_needed = target_bp - len(full_seq)
        if padding_needed > 0:
            intergenic_codons = ["GCA"] * (padding_needed // 3 + 1)
            full_seq += "".join(intergenic_codons)[:padding_needed]
        record = SeqRecord(Seq(full_seq), id=chr_name, name=chr_name[:16])
        record.features = features
        record.annotations["molecule_type"] = "DNA"
        record.annotations["organism"] = "Vitisneuro Phagochimeris"
        record.description = f"Vitisneuro synthetic chromosome {chr_name}"
        return record

    def build_cobra_model(self):
        """
        Constrói um modelo metabólico no COBRApy representando as funções
        dos genes do sistema Vitisneuro. Cada gene contribui com uma reação
        específica, desde síntese de biomassa até transporte e movimento.
        """
        if not COBRA_AVAILABLE:
            raise ImportError("COBRApy é necessário para esta funcionalidade. Instale com 'pip install cobra'")

        # Criação do modelo
        model = Model("Vitisneuro_Phagochimeris")
        model.description = "Modelo metabólico do líquido Vitisneuro simbiótico"

        # Compartimentos
        cyto = "c"   # citosol
        extra = "e"  # externo

        # Metabólitos básicos
        atp = Metabolite("atp_c", name="ATP", compartment=cyto)
        adp = Metabolite("adp_c", name="ADP", compartment=cyto)
        pi  = Metabolite("pi_c",  name="Fosfato inorgânico", compartment=cyto)
        h2o = Metabolite("h2o_c", name="Água", compartment=cyto)
        aa  = Metabolite("aa_c",  name="Pool de aminoácidos", compartment=cyto)  # genérico
        gluc = Metabolite("glu_c", name="Glicose", compartment=cyto)  # fonte de carbono/energia
        dopa = Metabolite("dopa_c", name="Dopamina", compartment=cyto)
        reflectin = Metabolite("refl_c", name="Reflectina (proteína de camuflagem)", compartment=cyto)
        fibronectin = Metabolite("fibro_c", name="Fibronectina (adesão)", compartment=cyto)
        biomass = Metabolite("biomass_c", name="Biomassa celular", compartment=cyto)
        o2 = Metabolite("o2_c", name="Oxigênio", compartment=cyto)
        co2 = Metabolite("co2_c", name="Dióxido de carbono", compartment=cyto)

        # Adiciona ao modelo
        model.add_metabolites([atp, adp, pi, h2o, aa, gluc, dopa, reflectin, fibronectin, biomass, o2, co2])

        # 1. Reação de produção de energia (glicólise simplificada)
        r_glycolysis = Reaction("GLYCOLYSIS")
        r_glycolysis.name = "Glicólise (produção de ATP)"
        r_glycolysis.lower_bound = 0  # irreversível na direção forward
        r_glycolysis.upper_bound = 1000.0
        r_glycolysis.add_metabolites({
            gluc: -1.0,
            adp: -2.0,
            pi: -2.0,
            atp: 2.0,
            h2o: 2.0,
            co2: 2.0  # simplificado
        })
        model.add_reactions([r_glycolysis])

        # 2. Síntese de aminoácidos (representação para ter pool)
        r_aa_synth = Reaction("AA_SYNTH")
        r_aa_synth.name = "Síntese de aminoácidos"
        r_aa_synth.lower_bound = 0
        r_aa_synth.upper_bound = 1000.0
        r_aa_synth.add_metabolites({
            gluc: -1.0,
            atp: -1.0,
            aa: 1.0,
            adp: 1.0,
            pi: 1.0
        })
        model.add_reactions([r_aa_synth])

        # 3. Reação de biomassa (crescimento) – usada como função objetivo
        r_biomass = Reaction("BIOMASS")
        r_biomass.name = "Formação de biomassa Vitisneuro"
        r_biomass.lower_bound = 0
        r_biomass.upper_bound = 1000.0
        # Consome metabólitos principais para gerar 1 unidade de biomassa
        r_biomass.add_metabolites({
            aa: -10.0,
            atp: -32.0,
            h2o: -20.0,
            biomass: 1.0,
            adp: 32.0,
            pi: 32.0
        })
        model.add_reactions([r_biomass])

        # 4. Reações específicas dos genes Vitisneuro
        # 4a. Síntese de dopamina (Neuro_Dopamine)
        r_dopa = Reaction("DOPA_SYN")
        r_dopa.name = "Síntese de Dopamina (via DRD1)"
        r_dopa.lower_bound = 0
        r_dopa.upper_bound = 1000.0
        r_dopa.add_metabolites({
            aa: -1.0,
            atp: -1.0,
            dopa: 1.0,
            adp: 1.0,
            pi: 1.0
        })
        r_dopa.gene_reaction_rule = "Neuro_Dopamine"
        model.add_reactions([r_dopa])

        # 4b. Produção de reflectina (camuflagem)
        r_refl = Reaction("REFL_SYN")
        r_refl.name = "Síntese de Reflectina"
        r_refl.lower_bound = 0
        r_refl.upper_bound = 1000.0
        r_refl.add_metabolites({
            aa: -2.0,
            atp: -2.0,
            reflectin: 1.0,
            adp: 2.0,
            pi: 2.0
        })
        r_refl.gene_reaction_rule = "Vinha_Camuflagem"
        model.add_reactions([r_refl])

        # 4c. Fibronectina (adesão)
        r_fibro = Reaction("FIBRO_SYN")
        r_fibro.name = "Síntese de Fibronectina"
        r_fibro.lower_bound = 0
        r_fibro.upper_bound = 1000.0
        r_fibro.add_metabolites({
            aa: -3.0,
            atp: -3.0,
            fibronectin: 1.0,
            adp: 3.0,
            pi: 3.0
        })
        r_fibro.gene_reaction_rule = "Adesao_Concreto"
        model.add_reactions([r_fibro])

        # 4d. Transporte de água (Aquaporina)
        h2o_e = Metabolite("h2o_e", name="Água externa", compartment=extra)
        model.add_metabolites([h2o_e])
        r_aqp = Reaction("AQP_TRANS")
        r_aqp.name = "Transporte de água (Aquaporina 1)"
        r_aqp.lower_bound = 0
        r_aqp.upper_bound = 1000.0
        r_aqp.add_metabolites({
            h2o_e: -1.0,
            h2o: 1.0
        })
        r_aqp.gene_reaction_rule = "Estomato_Vapor"
        model.add_reactions([r_aqp])

        # 4e. Movimento flagelar (consumo de ATP)
        r_motor = Reaction("MOTOR_ATP")
        r_motor.name = "Movimento flagelar (Dineína)"
        r_motor.lower_bound = 0
        r_motor.upper_bound = 1000.0
        r_motor.add_metabolites({
            atp: -1.0,
            h2o: -1.0,
            adp: 1.0,
            pi: 1.0
        })
        r_motor.gene_reaction_rule = "Bombinha_Motor"
        model.add_reactions([r_motor])

        # 4f. Sensor osmótico (transporte de K+ genérico)
        k_e = Metabolite("k_e", name="K+ externo", compartment=extra)
        k_c = Metabolite("k_c", name="K+ interno", compartment=cyto)
        model.add_metabolites([k_e, k_c])
        r_osm = Reaction("OSM_SENS")
        r_osm.name = "Sensor osmótico (EnvZ) / transporte iônico"
        r_osm.lower_bound = 0
        r_osm.upper_bound = 1000.0
        r_osm.add_metabolites({
            k_e: -1.0,
            atp: -1.0,
            k_c: 1.0,
            adp: 1.0,
            pi: 1.0
        })
        r_osm.gene_reaction_rule = "Sensor_Osmotico"
        model.add_reactions([r_osm])

        # 4g. Morfogênese (utiliza ATP e aminoácidos para reestruturação)
        r_morph = Reaction("MORPHO")
        r_morph.name = "Morfogênese da Vinha"
        r_morph.lower_bound = 0
        r_morph.upper_bound = 1000.0
        r_morph.add_metabolites({
            aa: -5.0,
            atp: -10.0,
            h2o: -5.0,
            adp: 10.0,
            pi: 10.0,
            biomass: 1.0  # contribui com biomassa
        })
        r_morph.gene_reaction_rule = "Morfogenese_Vinha"
        model.add_reactions([r_morph])

        # 4h. Lise celular (libera conteúdo, representado como exportação de biomassa)
        bio_e = Metabolite("bio_e", name="Biomassa externa", compartment=extra)
        model.add_metabolites([bio_e])
        r_lysis = Reaction("LYSIS")
        r_lysis.name = "Lise Celular (liberação de esporos)"
        r_lysis.lower_bound = 0
        r_lysis.upper_bound = 1000.0
        r_lysis.add_metabolites({
            biomass: -1.0,
            bio_e: 1.0,
            atp: -1.0,
            adp: 1.0,
            pi: 1.0
        })
        r_lysis.gene_reaction_rule = "Lise_Celular_Saida"
        model.add_reactions([r_lysis])

        # 4i. Esporulação (consome biomassa para formar esporo)
        spore_c = Metabolite("spore_c", name="Esporo infeccioso", compartment=cyto)
        model.add_metabolites([spore_c])
        r_spore = Reaction("SPORULATION")
        r_spore.name = "Formação de esporo"
        r_spore.lower_bound = 0
        r_spore.upper_bound = 1000.0
        r_spore.add_metabolites({
            biomass: -1.0,
            atp: -2.0,
            spore_c: 1.0,
            adp: 2.0,
            pi: 2.0
        })
        r_spore.gene_reaction_rule = "Esporo_Infeccioso"
        model.add_reactions([r_spore])

        # 4j. Atividade CRISPR/Cas9 (edição gênica, representada como consumo de ATP)
        r_crispr = Reaction("CRISPR")
        r_crispr.name = "Edição gênica (CRISPR/Cas9)"
        r_crispr.lower_bound = 0
        r_crispr.upper_bound = 1000.0
        r_crispr.add_metabolites({
            atp: -2.0,
            adp: 2.0,
            pi: 2.0
        })
        r_crispr.gene_reaction_rule = "CRISPR_Cas9_Cutter"
        model.add_reactions([r_crispr])

        # 4k. DNA ligase (reparo, consumindo ATP)
        r_ligase = Reaction("DNA_LIGASE")
        r_ligase.name = "Reparo de DNA (Ligase)"
        r_ligase.lower_bound = 0
        r_ligase.upper_bound = 1000.0
        r_ligase.add_metabolites({
            atp: -1.0,
            adp: 1.0,
            pi: 1.0
        })
        r_ligase.gene_reaction_rule = "DNA_Ligase_K"
        model.add_reactions([r_ligase])

        # Adiciona mais um metabólito externo de glicose para entrada
        gluc_e = Metabolite("glu_e", name="Glicose externa", compartment=extra)
        model.add_metabolites([gluc_e])
        r_gluc_up = Reaction("GLC_UPTAKE")
        r_gluc_up.name = "Captação de glicose"
        r_gluc_up.lower_bound = -10.0  # permite importação
        r_gluc_up.upper_bound = 1000.0
        r_gluc_up.add_metabolites({
            gluc_e: -1.0,
            gluc: 1.0
        })
        model.add_reactions([r_gluc_up])

        # Entrada de oxigênio
        o2_e = Metabolite("o2_e", name="Oxigênio externo", compartment=extra)
        model.add_metabolites([o2_e])
        r_o2_up = Reaction("O2_UPTAKE")
        r_o2_up.name = "Captação de O2"
        r_o2_up.lower_bound = -10.0
        r_o2_up.upper_bound = 1000.0
        r_o2_up.add_metabolites({
            o2_e: -1.0,
            o2: 1.0
        })
        model.add_reactions([r_o2_up])

        # Exportação de CO2
        r_co2_ex = Reaction("CO2_EXPORT")
        r_co2_ex.name = "Liberação de CO2"
        r_co2_ex.lower_bound = 0
        r_co2_ex.upper_bound = 1000.0
        r_co2_ex.add_metabolites({
            co2: -1.0,
            # sem metabólito externo, apenas sumidouro
        })
        # Criamos um sumidouro externo
        co2_e = Metabolite("co2_e", name="CO2 externo", compartment=extra)
        model.add_metabolites([co2_e])
        r_co2_ex.add_metabolites({co2_e: 1.0})
        model.add_reactions([r_co2_ex])

        # Define a função objetivo: maximizar biomassa
        model.objective = "BIOMASS"

        print(f"✅ Modelo COBRApy construído: {len(model.reactions)} reações, {len(model.metabolites)} metabólitos")
        return model


if __name__ == "__main__":
    engine = VitisneuroEngine()
    chromosomes = [engine.synthesize_pro_chromosome(name, cfg) for name, cfg in engine.karyotype.items()]

    # ── Exportar genomas ──────────────────────────────────────────────────────
    SeqIO.write(chromosomes, "Vitisneuro_Phagochimeris_Complete.gbk", "genbank")
    SeqIO.write(chromosomes, "Vitisneuro_Phagochimeris_Complete.fasta", "fasta")

    # ── Sequências AA (FASTA de proteínas) ───────────────────────────────────
    all_genes = [g for cfg in engine.karyotype.values() for g in cfg["genes"]]
    aa_records = []
    rna_records = []
    oligo_lines = []
    cds_lines = ["# CDS Summary — Vitisneuro Phagochimeris", ""]

    for gene_name in all_genes:
        prot = engine.get_clean_protein(gene_name)
        dna = engine.encode_to_dna(prot)
        rna = engine.dna_to_rna(dna)
        oligo = engine.generate_oligo(dna, gene_name)

        # AA record
        aa_rec = SeqRecord(
            Seq(prot),
            id=gene_name,
            name=gene_name[:16],
            description=f"Vitisneuro protein | {len(prot)} aa",
        )
        aa_records.append(aa_rec)

        # RNA record
        rna_rec = SeqRecord(
            Seq(rna),
            id=gene_name,
            name=gene_name[:16],
            description=f"Vitisneuro mRNA | {len(rna)} nt",
        )
        rna_rec.annotations["molecule_type"] = "RNA"
        rna_records.append(rna_rec)

        # Oligo lines
        oligo_lines.append(f">{gene_name}_FWD\n{oligo['forward']}")
        oligo_lines.append(f">{gene_name}_REV\n{oligo['reverse']}")

        # CDS summary
        cds_lines.append(f"[CDS] {gene_name}")
        cds_lines.append(f"  AA length : {len(prot)} aa")
        cds_lines.append(f"  DNA length: {len(dna)} bp")
        cds_lines.append(f"  RNA length: {len(rna)} nt")
        cds_lines.append(f"  Fwd oligo : {oligo['forward']}")
        cds_lines.append(f"  Rev oligo : {oligo['reverse']}")
        # Verify no internal stop codons in DNA
        stop_codons = {"TAA", "TAG", "TGA"}
        internal_stops = [dna[i:i+3] for i in range(0, len(dna)-3, 3) if dna[i:i+3] in stop_codons]
        cds_lines.append(f"  Stop codons inside CDS: {len(internal_stops)} (expected 0)")
        cds_lines.append("")

    SeqIO.write(aa_records, "Vitisneuro_Proteins.faa", "fasta")
    SeqIO.write(rna_records, "Vitisneuro_RNA.fasta", "fasta")

    with open("Vitisneuro_Oligos.fasta", "w") as fh:
        fh.write("\n".join(oligo_lines) + "\n")

    with open("Vitisneuro_CDS_Summary.txt", "w") as fh:
        fh.write("\n".join(cds_lines) + "\n")

    print("\n=== SISTEMA VITISNEURO UNIFICADO E PRONTO ===")
    print(f"- Total de Cromossomos : {len(chromosomes)}")
    print(f"- Genes processados    : {len(all_genes)}")
    print("- Vitisneuro_Phagochimeris_Complete.gbk  (genoma + features CDS)")
    print("- Vitisneuro_Phagochimeris_Complete.fasta (sequências DNA)")
    print("- Vitisneuro_Proteins.faa                (sequências AA por gene)")
    print("- Vitisneuro_RNA.fasta                   (sequências RNA/mRNA)")
    print("- Vitisneuro_Oligos.fasta                (primers Fwd/Rev 20-mer)")
    print("- Vitisneuro_CDS_Summary.txt             (marcadores CDS detalhados)")

    # COBRApy: modelagem e análise se disponível
    if COBRA_AVAILABLE:
        print("\n--- Construindo modelo metabólico COBRApy ---")
        model = engine.build_cobra_model()

        # Exportar modelo em SBML
        write_sbml_model(model, "Vitisneuro_metabolic_model.xml")
        print("📄 Modelo metabólico exportado: Vitisneuro_metabolic_model.xml")

        # Simulação FBA
        solution = model.optimize()
        print(f"\n🔬 Otimização FBA concluída:")
        print(f"   Status: {solution.status}")
        print(f"   Biomassa máxima: {solution.objective_value:.4f} h⁻¹")
        print(f"   Fluxo de glicose importada: {solution.fluxes['GLC_UPTAKE']:.4f}")
        print(f"   Fluxo de O2 importado: {solution.fluxes['O2_UPTAKE']:.4f}")
        print(f"   ATP consumido total (simples visualização):")
        # Listar alguns fluxos de reações Vitisneuro
        for rxn_id in ["MOTOR_ATP", "DOPA_SYN", "REFL_SYN", "FIBRO_SYN", "CRISPR", "SPORULATION"]:
            if rxn_id in solution.fluxes:
                print(f"      {rxn_id}: {solution.fluxes[rxn_id]:.4f}")
        print("\n💡 O modelo está pronto para análises de knockout e engenharia metabólica.")
    else:
        print("\n⚠️  Instale o COBRApy para executar a modelagem metabólica: pip install cobra")