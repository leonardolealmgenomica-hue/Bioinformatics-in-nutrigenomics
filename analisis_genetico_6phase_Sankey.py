"""
SANKEY DIAGRAM FOR NUTRIGENOMICS ANALYSIS - REAL DATA
Gene Variants → Variant Types → Tissues (1–2 shared per gene) → Biological Process Category → Disease Category
Color of edges = variant (one color per gene/rsID along the whole path)
"""

import sys
import warnings
warnings.filterwarnings('ignore')

import pandas as pd
from collections import Counter
from pathlib import Path

import holoviews as hv
from holoviews import opts
hv.extension('bokeh')

# Comprobar openpyxl para exportar Excel
try:
    import openpyxl  # noqa: F401
except ImportError:
    print("❌ ERROR: openpyxl is not installed")
    print("   Instala con: py -3.11 -m pip install openpyxl")
    sys.exit(1)

BASE_DIR = Path(__file__).resolve().parent
print("=" * 80)
print("🌊 CREATING SANKEY DIAGRAM - NUTRIGENOMICS FLOW (REAL DATA)")
print("Working directory:", BASE_DIR)
print("=" * 80)

# ============================================================================
# REAL DATA (DETALLE + CATEGORÍAS PARA EL SANKEY)
#   AHORA PERMITIMOS MÚLTIPLES disease_category_extra POR GEN
# ============================================================================

sankey_data = {
    'rs9282541': {
        'gene': 'ABCA1',
        'variant_type': 'Missense',
        'primary_tissues': ['Liver', 'Macrophages', 'Small Intestine'],
        'biological_processes': ['Cholesterol efflux', 'HDL biogenesis', 'Reverse cholesterol transport'],
        'diseases': ['Low HDL cholesterol', 'Atherosclerosis', 'Coronary artery disease'],
        'process_category': 'Lipid metabolism',
        'disease_category': 'Dyslipidemia',
        'disease_category_extra': [],
        'reference': 'Villarreal-Molina et al. 2007 NEJM'
    },
    'rs1761667': {
        'gene': 'CD36',
        'variant_type': 'Intronic',
        # Incluimos lengua explícitamente, compartida con TAS1R2
        'primary_tissues': ['Tongue', 'Adipose Tissue', 'Liver', 'Muscle'],
        'biological_processes': ['Fatty acid uptake', 'Lipid oxidation', 'Insulin resistance'],
        'diseases': ['Metabolic syndrome', 'Type 2 diabetes', 'Dyslipidemia'],
        'process_category': 'Lipid metabolism',
        'disease_category': 'Dyslipidemia',
        'disease_category_extra': [],
        'reference': 'Corpeleijn et al. 2006 Diabetes'
    },
    'rs1800497': {
        'gene': 'DRD2',
        'variant_type': 'Missense',
        'primary_tissues': ['Brain', 'Striatum', 'Hypothalamus'],
        'biological_processes': ['Dopamine signaling', 'Reward processing', 'Food motivation'],
        'diseases': ['Obesity', 'Binge eating', 'Substance abuse'],
        'process_category': 'Appetite & reward signaling',
        'disease_category': 'Obesity',
        'disease_category_extra': [],
        'reference': 'Stice et al. 2008 Science'
    },
    'rs1799883': {
        'gene': 'FABP2',
        'variant_type': 'Missense',
        'primary_tissues': ['Small Intestine', 'Liver', 'Adipose Tissue'],
        'biological_processes': ['Fatty acid absorption', 'Lipid transport', 'Insulin signaling'],
        'diseases': ['Insulin resistance', 'Type 2 diabetes', 'Obesity'],
        'process_category': 'Lipid metabolism',
        # Principal: diabetes, extra: dyslipidemia
        'disease_category': 'Type 2 diabetes',
        'disease_category_extra': ['Dyslipidemia'],
        'reference': 'Baier et al. 1995 J Clin Invest'
    },
    'rs9939609': {
        'gene': 'FTO',
        'variant_type': 'Intronic',
        # Relevante: cerebro + tejido adiposo + hígado (dejaremos 1–2 compartidos)
        'primary_tissues': ['Brain', 'Adipose Tissue', 'Liver', 'Hypothalamus', 'Pancreas'],
        'biological_processes': ['Energy homeostasis', 'Adipogenesis', 'Appetite regulation'],
        'diseases': ['Obesity', 'Type 2 diabetes', 'Metabolic syndrome'],
        'process_category': 'Appetite & reward signaling',
        'disease_category': 'Obesity',
        'disease_category_extra': [],
        'reference': 'Claussnitzer et al. 2015 NEJM'
    },
    'rs25640': {
        'gene': 'HSD17B4',
        'variant_type': 'Missense',
        'primary_tissues': ['Liver', 'Adipose Tissue', 'Brain'],
        'biological_processes': ['Fatty acid oxidation', 'Peroxisomal metabolism', 'Steroid metabolism'],
        'diseases': ['Hyperlipidemia', 'Fatty liver disease', 'Metabolic disorders'],
        'process_category': 'Lipid metabolism',
        'disease_category': 'Liver disease',
        'disease_category_extra': [],
        'reference': 'Moller et al. 2003 Diabetologia'
    },
    'rs4988235': {
        'gene': 'LCT',
        'variant_type': 'Regulatory',
        'primary_tissues': ['Small Intestine', 'Colon', 'Duodenum'],
        'biological_processes': ['Lactose digestion', 'Carbohydrate metabolism', 'Nutrient absorption'],
        'diseases': ['Lactose intolerance', 'Irritable bowel syndrome', 'Malabsorption'],
        'process_category': 'Glucose / carbohydrate metabolism',
        # Principal: gastrointestinal, extra: dyslipidemia
        'disease_category': 'Gastrointestinal disorders',
        'disease_category_extra': ['Dyslipidemia'],
        'reference': 'Enattah et al. 2002 Nat Genet'
    },
    'rs5930': {
        'gene': 'LDLR',
        'variant_type': 'Synonymous',
        'primary_tissues': ['Liver', 'Adrenal gland', 'Arterial wall'],
        'biological_processes': ['LDL uptake', 'Cholesterol homeostasis', 'Lipoprotein metabolism'],
        'diseases': ['Hypercholesterolemia', 'Familial hypercholesterolemia', 'Cardiovascular disease'],
        'process_category': 'Lipid metabolism',
        'disease_category': 'Dyslipidemia',
        'disease_category_extra': [],
        'reference': 'Hobbs et al. 1990 Annu Rev Genet'
    },
    'rs4374383': {
        'gene': 'MERTK',
        'variant_type': 'Intronic',
        'primary_tissues': ['Adipose Tissue', 'Macrophages', 'Retina'],
        'biological_processes': ['Insulin sensitivity', 'Inflammation regulation', 'Phagocytosis'],
        'diseases': ['Type 2 diabetes', 'Obesity', 'Insulin resistance'],
        'process_category': 'Glucose / insulin metabolism',
        # Principal: diabetes, extra: liver disease
        'disease_category': 'Type 2 diabetes',
        'disease_category_extra': ['Liver disease'],
        'reference': 'Karunakaran et al. 2015 Diabetes'
    },
    'rs1801133': {
        'gene': 'MTHFR',
        'variant_type': 'Missense',
        'primary_tissues': ['Liver', 'Brain', 'Kidney'],
        'biological_processes': ['Folate metabolism', 'Homocysteine metabolism', 'DNA methylation'],
        'diseases': ['Hyperhomocysteinemia', 'Cardiovascular disease', 'Neural tube defects'],
        'process_category': 'One-carbon / folate metabolism',
        # Principal: cardiovascular, extra: diabetes
        'disease_category': 'Cardiovascular disease',
        'disease_category_extra': ['Type 2 diabetes'],
        'reference': 'Frosst et al. 1995 Nat Genet'
    },
    'rs738409': {
        'gene': 'PNPLA3',
        'variant_type': 'Missense',
        'primary_tissues': ['Liver', 'Adipose Tissue', 'Skin'],
        'biological_processes': ['Triglyceride hydrolysis', 'Lipid droplet remodeling', 'Hepatic steatosis'],
        'diseases': ['NAFLD', 'Hepatic steatosis', 'Liver cirrhosis'],
        'process_category': 'Lipid metabolism',
        'disease_category': 'Liver disease',
        'disease_category_extra': [],
        'reference': 'Romeo et al. 2008 Nat Genet'
    },
    'rs4240624': {
        'gene': 'PPP1R3B',
        'variant_type': 'Intronic',
        'primary_tissues': ['Liver', 'Muscle', 'Heart'],
        'biological_processes': ['Glycogen synthesis', 'Glucose metabolism', 'Insulin signaling'],
        'diseases': ['Type 2 diabetes', 'Insulin resistance', 'Metabolic syndrome'],
        'process_category': 'Glucose / insulin metabolism',
        # Principal: diabetes, extra: liver disease
        'disease_category': 'Type 2 diabetes',
        'disease_category_extra': ['Liver disease'],
        'reference': 'Rung et al. 2009 Nat Genet'
    },
    'rs35874116': {
        'gene': 'TAS1R2',
        'variant_type': 'Missense',
        'primary_tissues': ['Tongue', 'Small Intestine', 'Pancreas'],
        'biological_processes': ['Sweet taste perception', 'Glucose sensing', 'Insulin secretion'],
        'diseases': ['Sugar preference', 'Obesity', 'Type 2 diabetes'],
        'process_category': 'Taste & nutrient sensing',
        'disease_category': 'Obesity',
        'disease_category_extra': [],
        'reference': 'Eny et al. 2010 Physiol Genomics'
    }
}

# ============================================================================
# SELECCIÓN DE TEJIDOS COMPARTIDOS (SOLO 1–2 POR GEN)
# ============================================================================

all_tissues_list = []
for d in sankey_data.values():
    all_tissues_list.extend(d['primary_tissues'])

tissue_total_counts = Counter(all_tissues_list)
shared_tissues = {t for t, c in tissue_total_counts.items() if c >= 2}

tissue_priority = [
    'Liver',
    'Adipose Tissue',
    'Brain',
    'Hypothalamus',
    'Tongue',
    'Small Intestine',
    'Pancreas',
    'Muscle',
    'Macrophages',
    'Colon',
    'Duodenum',
    'Retina',
    'Kidney',
    'Skin',
    'Heart',
    'Arterial wall',
    'Adrenal gland'
]
priority_map = {t: i for i, t in enumerate(tissue_priority)}

def pick_tissues_for_variant(data_dict):
    prim = data_dict['primary_tissues']
    candidates = [t for t in prim if t in shared_tissues]

    if not candidates:
        return prim[:1]

    candidates_sorted = sorted(candidates, key=lambda t: priority_map.get(t, 999))
    return candidates_sorted[:2]

# ============================================================================
# BUILD CONNECTION NETWORK (Variant → Type → 1–2 Tissues → Process → Disease(s))
# ============================================================================

print("📊 Building connection network from real data...")

all_connections = []

for rsid, data in sankey_data.items():
    gene = data['gene']
    variant_label = f"{gene} ({rsid})"
    variant_type = data['variant_type']
    process_cat = data['process_category']

    # Lista de categorías de enfermedad: principal + extras
    disease_primary = data['disease_category']
    disease_extra = data.get('disease_category_extra', [])
    disease_cats_for_variant = [disease_primary] + list(disease_extra)

    tissues_to_use = pick_tissues_for_variant(data)

    # Level I → II: Variant → Variant Type
    all_connections.append({
        'source': variant_label,
        'target': variant_type,
        'value': 3.0,
        'variant': variant_label
    })

    # Para cada tejido: Type → Tissue → Process → (1–n Disease categories)
    for tissue in tissues_to_use:
        all_connections.append({
            'source': variant_type,
            'target': tissue,
            'value': 2.0,
            'variant': variant_label
        })

        all_connections.append({
            'source': tissue,
            'target': process_cat,
            'value': 1.5,
            'variant': variant_label
        })

        for dcat in disease_cats_for_variant:
            all_connections.append({
                'source': process_cat,
                'target': dcat,
                'value': 1.0,
                'variant': variant_label
            })

df_connections = pd.DataFrame(all_connections)
print(f"✅ Created {len(df_connections)} connections from {len(sankey_data)} variants")

# ============================================================================
# NODOS Y CLASIFICACIÓN POR NIVEL
# ============================================================================

variant_labels = [f"{d['gene']} ({rsid})" for rsid, d in sankey_data.items()]
variant_types = sorted({d['variant_type'] for d in sankey_data.values()})

tissues_used = sorted({
    row['target'] for row in all_connections
    if row['source'] in variant_types
})
process_cats = sorted({d['process_category'] for d in sankey_data.values()})

# Todas las disease categories: principal + extras
all_disease_cats = set()
for d in sankey_data.values():
    all_disease_cats.add(d['disease_category'])
    all_disease_cats.update(d.get('disease_category_extra', []))
disease_cats = sorted(all_disease_cats)

links = df_connections[['source', 'target', 'value', 'variant']].copy()

def classify_node(node: str) -> str:
    if node in variant_labels:
        return "Variant"
    if node in variant_types:
        return "Variant type"
    if node in tissues_used:
        return "Tissue"
    if node in process_cats:
        return "Process"
    if node in disease_cats:
        return "Disease"
    return "Other"

nodes_unique = pd.unique(pd.concat([links['source'], links['target']]))
nodes_df = pd.DataFrame({
    'node': nodes_unique,
    'level': [classify_node(n) for n in nodes_unique]
})
nodes_ds = hv.Dataset(nodes_df, kdims='node', vdims=['level'])

# ============================================================================
# HOOK PARA SUBIR TAMAÑO DE LETRAS Y FORZAR ARIAL
# ============================================================================

def big_labels_hook(plot, element):
    """
    Aumenta tamaño de fuente y fuerza Arial en las etiquetas (Bokeh Glyphs de texto).
    """
    from bokeh.models import GlyphRenderer

    for r in plot.state.renderers:
        if isinstance(r, GlyphRenderer):
            glyph = r.glyph
            if hasattr(glyph, "text_font"):
                glyph.text_font = "Arial"
                glyph.text_font_size = "18pt"

# ============================================================================
# SANKEY CON HOLOVIEWS (COLOR POR VARIANTE, MÁX 2 TEJIDOS COMPARTIDOS)
# ============================================================================

sankey = hv.Sankey(
    (links, nodes_ds),
    kdims=['source', 'target'],
    vdims=['value', 'variant']
)

WIDTH_PX = 1800
HEIGHT_PX = 900

sankey = sankey.opts(
    opts.Sankey(
        width=WIDTH_PX,
        height=HEIGHT_PX,
        label_position='outer',
        fontsize={'title': 18, 'labels': 14},
        cmap='Set2',       # nodos por nivel
        edge_cmap='tab20', # aristas por variante
        node_color='level',
        edge_color='variant',
        edge_alpha=0.9,
        node_alpha=0.95,
        bgcolor='white',
        show_values=False,
        title="Nutrigenetic Variant Flow: Molecular Mechanisms to Clinical Phenotypes",
        hooks=[big_labels_hook],
    )
)

# ============================================================================
# SAVE FIGURE (HTML INTERACTIVO)
# ============================================================================

print("\n💾 Saving figure (HTML)...")

html_path = BASE_DIR / 'Sankey_Nutrigenomics_RealData.html'

try:
    hv.save(sankey, html_path)
    print(f"✅ Saved HTML: {html_path}")
except Exception as e:
    print(f"⚠️ HTML export failed: {e}")

# ============================================================================
# EXPORT DATA TABLES
# ============================================================================

df_connections.to_csv(BASE_DIR / 'sankey_connections_real.csv', index=False)
print("✅ Saved: sankey_connections_real.csv")

summary = []
for rsid, data in sankey_data.items():
    tissues_used_for_variant = pick_tissues_for_variant(data)
    all_dis_cats = [data['disease_category']] + list(data.get('disease_category_extra', []))
    summary.append({
        'rsID': rsid,
        'Gene': data['gene'],
        'Variant_Type': data['variant_type'],
        'Primary_Tissues_Used_in_Sankey': '; '.join(tissues_used_for_variant),
        'Process_Category': data['process_category'],
        'Disease_Categories_Used_in_Sankey': '; '.join(all_dis_cats),
        'Associated_Diseases_Detailed': '; '.join(data['diseases']),
        'Reference': data['reference']
    })
pd.DataFrame(summary).to_csv(BASE_DIR / 'variant_annotations_real.csv', index=False)
print("✅ Saved: variant_annotations_real.csv")

supp_table = []
for rsid, data in sankey_data.items():
    all_dis_cats = [data['disease_category']] + list(data.get('disease_category_extra', []))
    supp_table.append({
        'Variant': f"{data['gene']} ({rsid})",
        'Variant_Type': data['variant_type'],
        'All_Tissues_Listed': '; '.join(data['primary_tissues']),
        'Biological_Processes_Listed': '; '.join(data['biological_processes']),
        'Process_Category_Used_in_Sankey': data['process_category'],
        'Disease_Categories_Used_in_Sankey': '; '.join(all_dis_cats),
        'Associated_Diseases_Detailed': '; '.join(data['diseases']),
        'Key_Reference': data['reference']
    })

pd.DataFrame(supp_table).to_excel(
    BASE_DIR / 'Supplementary_Table_Variants.xlsx',
    index=False,
    engine='openpyxl'
)
print("✅ Saved: Supplementary_Table_Variants.xlsx")

# ============================================================================
# STATISTICAL SUMMARY
# ============================================================================

print("\n" + "=" * 80)
print("📊 SANKEY DIAGRAM STATISTICS (REAL DATA, SHARED 1–2 TISSUES PER GENE)")
print("=" * 80)

print(f"""
🧬 Total Genetic Variants Analyzed: {len(sankey_data)}
🔗 Total Connections: {len(df_connections)}
📍 Unique Nodes: {len(nodes_unique)}
""")

print("🏥 TISSUES USED (AFTER SHARED+PRIORITY FILTER, MAX 2 PER GENE):")
tissue_counts_used = Counter()
for rsid, data in sankey_data.items():
    for t in pick_tissues_for_variant(data):
        tissue_counts_used[t] += 1
for tissue, count in tissue_counts_used.most_common():
    print(f"   • {tissue}: {count} variants")

print("\n🔬 PROCESS CATEGORIES:")
proc_counts = Counter([d['process_category'] for d in sankey_data.values()])
for proc, count in proc_counts.most_common():
    print(f"   • {proc}: {count} variants")

print("\n🩺 DISEASE CATEGORIES (PRIMARY + EXTRA):")
all_dis_for_counts = []
for d in sankey_data.values():
    all_dis_for_counts.append(d['disease_category'])
    all_dis_for_counts.extend(d.get('disease_category_extra', []))
dis_counts = Counter(all_dis_for_counts)
for dis, count in dis_counts.most_common():
    print(f"   • {dis}: {count} variants")

print("\n🎉 PUBLICATION-READY SANKEY DIAGRAM COMPLETED!")
print("=" * 80)
print(f"\n💡 Files ready in: {BASE_DIR}")
