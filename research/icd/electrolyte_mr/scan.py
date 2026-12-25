import json,urllib.request,urllib.parse,time,sys
from concurrent.futures import ThreadPoolExecutor
U="https://www.ebi.ac.uk/europepmc/webservices/rest/search?"
def cnt(q):
    for a in range(5):
        try:
            with urllib.request.urlopen(U+urllib.parse.urlencode(dict(query=q,format='json',pageSize=1,resultType='idlist')),timeout=60) as r: return json.load(r)['hitCount']
        except Exception as e: time.sleep(2*(a+1)); err=e
    return None
def f(field,ts): return "("+" OR ".join(f'{field}:"{t}"' for t in ts)+")"
X={ # exposure synonyms
"potassium":["serum potassium","plasma potassium","hyperkalemia","hypokalemia","potassium level","potassium levels"],
"sodium":["serum sodium","hyponatremia","hypernatremia","sodium level"],
"chloride":["serum chloride","hypochloremia","chloride level","chloride levels"],
"magnesium":["serum magnesium","hypomagnesemia","magnesium level","magnesium levels"],
"phosphate":["serum phosphate","serum phosphorus","hyperphosphatemia","phosphate level","phosphate levels"],
"calcium":["serum calcium","hypercalcemia","hypocalcemia","calcium level","calcium levels"],
"PTH":["parathyroid hormone","hyperparathyroidism"],
"ALP":["alkaline phosphatase"],
"GGT":["gamma-glutamyl transferase","gamma-glutamyltransferase","γ-glutamyl transferase","GGT"],
"bilirubin":["serum bilirubin","total bilirubin","bilirubin level","bilirubin levels"],
"LDH":["lactate dehydrogenase"],
"CK":["creatine kinase"],
"total_protein_globulin":["serum globulin","total protein level","total protein levels","albumin-to-globulin ratio","albumin/globulin ratio","serum total protein"],
"BUN":["blood urea nitrogen","serum urea"],
"urate":["uric acid","serum urate","hyperuricemia"],
"cystatinC":["cystatin C"],
"platelet":["platelet count","thrombocytopenia","mean platelet volume"],
"RDW":["red cell distribution width","red blood cell distribution width"],
"hemoglobin":["hemoglobin level","hemoglobin levels","anemia","anaemia"],
"NLR_neutrophil":["neutrophil-to-lymphocyte ratio","neutrophil count","neutrophil to lymphocyte ratio"],
"monocyte":["monocyte count","monocyte-to-HDL","monocyte to high-density"],
"eosinophil":["eosinophil count","eosinophilia","blood eosinophil"],
"fibrinogen":["fibrinogen"],
"ferritin_iron":["serum ferritin","serum iron","iron deficiency","transferrin saturation"],
"homocysteine":["homocysteine"],
"IGF1":["insulin-like growth factor 1","insulin-like growth factor-1","IGF-1"],
"SHBG":["sex hormone-binding globulin","SHBG"],
"TSH":["thyroid-stimulating hormone","thyrotropin","subclinical hypothyroidism"],
"cortisol":["plasma cortisol","serum cortisol","morning cortisol"],
"NTproBNP":["NT-proBNP","natriuretic peptide"],
"troponin":["cardiac troponin","troponin"],
"galectin3":["galectin-3"],
"GDF15":["GDF-15","GDF15","growth differentiation factor 15"],
"suPAR":["suPAR","urokinase plasminogen activator receptor"],
"lipase_amylase":["serum amylase","serum lipase","amylase level","lipase level"],
"grip":["grip strength","sarcopenia"],
"lung_function":["FEV1","forced vital capacity"],
"resting_HR":["resting heart rate"],
"heel_BMD":["bone mineral density"],
"Lp(a)":["lipoprotein(a)"],
}
D={"CKD":["chronic kidney disease","diabetic nephropathy","diabetic kidney disease"],"AKI":["acute kidney injury"],"kidney_stone":["kidney stone","kidney stones","nephrolithiasis","urolithiasis"],
"stroke":["ischemic stroke","stroke"],"ICH_SAH":["intracerebral hemorrhage","subarachnoid hemorrhage","intracranial aneurysm"],"AF":["atrial fibrillation"],"HF":["heart failure"],"CAD":["coronary artery disease","coronary heart disease","myocardial infarction"],
"PAD":["peripheral artery disease","peripheral arterial disease"],"aortic":["aortic aneurysm","aortic dissection"],"aortic_stenosis":["aortic stenosis","aortic valve"],"VTE":["venous thromboembolism","pulmonary embolism","deep vein thrombosis"],
"T2D":["type 2 diabetes"],"GDM":["gestational diabetes"],"retinopathy":["diabetic retinopathy"],"NAFLD":["fatty liver","NAFLD","MASLD"],"cirrhosis":["cirrhosis"],"HCC":["hepatocellular carcinoma"],"gallstone":["gallstone","gallstones","cholelithiasis","cholecystitis"],"pancreatitis":["pancreatitis"],
"COPD":["COPD","chronic obstructive pulmonary disease"],"asthma":["asthma"],"IPF":["pulmonary fibrosis","interstitial lung disease"],"pneumonia":["pneumonia"],"sepsis":["sepsis","septic"],"TB":["tuberculosis"],"pneumothorax":["pneumothorax"],"OSA":["sleep apnea"],
"dementia":["dementia","Alzheimer's disease","cognitive decline"],"PD":["Parkinson's disease"],"epilepsy":["epilepsy"],"migraine":["migraine"],"MS":["multiple sclerosis"],"ALS":["amyotrophic lateral sclerosis"],"depression":["depression","depressive"],"schizophrenia":["schizophrenia"],"bipolar":["bipolar disorder"],"delirium":["delirium"],
"osteoporosis_fracture":["osteoporosis","fracture","fractures"],"OA":["osteoarthritis"],"RA":["rheumatoid arthritis"],"gout":["gout"],"SLE":["lupus"],"AS":["ankylosing spondylitis"],
"psoriasis":["psoriasis"],"AD_derm":["atopic dermatitis"],"IBD":["inflammatory bowel disease","ulcerative colitis","Crohn's disease"],"GERD_PUD":["peptic ulcer","gastroesophageal reflux"],
"glaucoma":["glaucoma"],"AMD":["macular degeneration"],"cataract":["cataract"],"hearing":["hearing loss"],"periodontitis":["periodontitis"],
"preeclampsia":["preeclampsia","pre-eclampsia"],"PCOS":["polycystic ovary"],"endometriosis":["endometriosis"],"BPH":["benign prostatic hyperplasia"],"preterm":["preterm birth"],
"CRC":["colorectal cancer"],"gastric":["gastric cancer"],"lung_ca":["lung cancer"],"breast":["breast cancer"],"prostate":["prostate cancer"],"pancreatic_ca":["pancreatic cancer"],"thyroid_ca":["thyroid cancer"],"bladder":["bladder cancer"],"RCC":["renal cell carcinoma","kidney cancer"],"esophageal":["esophageal cancer","esophageal squamous"]}
OBS='(TITLE_ABS:"cohort" OR TITLE_ABS:"cross-sectional" OR TITLE_ABS:"case-control" OR TITLE_ABS:"NHANES" OR TITLE_ABS:"hazard ratio" OR TITLE_ABS:"odds ratio")'
MR='(TITLE_ABS:"mendelian randomization" OR TITLE_ABS:"mendelian randomisation" OR TITLE_ABS:"genetically predicted" OR TITLE_ABS:"genetically proxied" OR TITLE_ABS:"genetically determined")'
if __name__=="__main__":
    J=[]
    for x,xs in X.items():
        for d,ds in D.items():
            J.append((x,d,'obs',f"{f('TITLE_ABS',xs)} AND {f('TITLE',ds)} AND {OBS} NOT {MR} AND SRC:MED"))
            J.append((x,d,'mr',f"{f('TITLE_ABS',xs)} AND {f('TITLE_ABS',ds)} AND {MR}"))
    t=time.time()
    with ThreadPoolExecutor(8) as ex: R=list(ex.map(lambda j:(j[0],j[1],j[2],cnt(j[3])),J))
    json.dump(R,open('scan.json','w')); print(len(R),sum(r[3] is None for r in R),time.time()-t)
