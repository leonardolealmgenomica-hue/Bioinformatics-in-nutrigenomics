# -*- coding: utf-8 -*-
"""
ANÁLISIS DE EXPRESIÓN GÉNICA - GENES NUTRIGENÉTICOS
Base de datos simuladas basadas en literatura científica
"""

import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np

print("=" * 70)
print("🧬 ANÁLISIS DE EXPRESIÓN GÉNICA - GENES NUTRIGENÉTICOS")
print("=" * 70)

# ============================================================================
# DATOS DE EXPRESIÓN BASADOS EN LITERATURA CIENTÍFICA
# ============================================================================

# Datos de expresión en TPM (Transcripts Per Million) basados en GTEx y literatura
datos_expresion = {
    'gen': ['ABCA1', 'CD36', 'DRD2', 'FABP2', 'FTO', 'HSD17B4', 
            'LCT', 'LDLR', 'MERTK', 'MTHFR', 'PNPLA3', 'PPP1R3B', 'TAS1R2'],
    
    # Expresión en tejidos clave (TPM)
    'higado': [25.6, 15.2, 2.3, 12.4, 18.9, 22.3, 3.2, 35.8, 18.9, 28.4, 32.6, 25.3, 3.2],
    'intestino': [18.3, 32.1, 5.1, 38.9, 12.4, 8.9, 42.5, 12.3, 7.2, 15.7, 8.7, 6.7, 12.4],
    'tejido_adiposo': [12.1, 28.7, 3.8, 15.7, 32.1, 18.7, 2.1, 8.9, 9.8, 10.3, 18.9, 8.9, 4.2],
    'cerebro': [8.4, 3.2, 45.2, 4.2, 28.7, 5.2, 1.8, 6.7, 5.1, 12.8, 4.3, 3.8, 8.7],
    'musculo': [6.2, 10.3, 2.1, 6.2, 15.3, 7.8, 1.2, 8.4, 6.7, 8.9, 5.4, 12.8, 2.1],
    'lengua': [3.2, 4.1, 2.8, 3.8, 8.9, 3.2, 1.5, 4.2, 3.8, 5.7, 3.1, 4.2, 38.9]
}

# Información funcional adicional
info_funcional = {
    'ABCA1': {'funcion': 'Transporte colesterol HDL', 'localizacion': 'Membrana', 'pathway': 'Metabolismo lípidos'},
    'CD36': {'funcion': 'Receptor ácidos grasos', 'localizacion': 'Membrana', 'pathway': 'Absorción lípidos'},
    'DRD2': {'funcion': 'Receptor dopamina', 'localizacion': 'Membrana', 'pathway': 'Neurotransmisión'},
    'FABP2': {'funcion': 'Proteína unión ácidos grasos', 'localizacion': 'Citoplasma', 'pathway': 'Transporte lípidos'},
    'FTO': {'funcion': 'Regulación apetito y metabolismo', 'localizacion': 'Núcleo', 'pathway': 'Regulación energética'},
    'HSD17B4': {'funcion': 'Metabolismo esteroides', 'localizacion': 'Peroxisoma', 'pathway': 'Metabolismo esteroides'},
    'LCT': {'funcion': 'Persistencia lactasa', 'localizacion': 'Membrana', 'pathway': 'Digestión carbohidratos'},
    'LDLR': {'funcion': 'Receptor LDL colesterol', 'localizacion': 'Membrana', 'pathway': 'Metabolismo colesterol'},
    'MERTK': {'funcion': 'Señalización celular hepática', 'localizacion': 'Membrana', 'pathway': 'Señalización celular'},
    'MTHFR': {'funcion': 'Metabolismo folato', 'localizacion': 'Citoplasma', 'pathway': 'Metabolismo vitaminas'},
    'PNPLA3': {'funcion': 'Metabolismo lípidos hepáticos', 'localizacion': 'Membrana', 'pathway': 'Metabolismo lípidos'},
    'PPP1R3B': {'funcion': 'Regulación glucógeno', 'localizacion': 'Citoplasma', 'pathway': 'Metabolismo glucosa'},
    'TAS1R2': {'funcion': 'Receptor sabor dulce', 'localizacion': 'Membrana', 'pathway': 'Percepción sensorial'}
}

# Crear DataFrame principal
df_expresion = pd.DataFrame(datos_expresion)

# Añadir información funcional
df_expresion['funcion'] = df_expresion['gen'].map(lambda x: info_funcional[x]['funcion'])
df_expresion['localizacion'] = df_expresion['gen'].map(lambda x: info_funcional[x]['localizacion'])
df_expresion['pathway'] = df_expresion['gen'].map(lambda x: info_funcional[x]['pathway'])

print("✅ Datos de expresión génica creados exitosamente")
print(f"📊 Genes analizados: {len(df_expresion)}")
print(f"🧬 Tejidos evaluados: {len([col for col in df_expresion.columns if col not in ['gen', 'funcion', 'localizacion', 'pathway']])}")

# ============================================================================
# ANÁLISIS EXPLORATORIO
# ============================================================================

print("\n" + "=" * 70)
print("🔍 ANÁLISIS EXPLORATORIO DE EXPRESIÓN GÉNICA")
print("=" * 70)

# 1. Genes con mayor expresión promedio
df_expresion['expresion_promedio'] = df_expresion[['higado', 'intestino', 'tejido_adiposo', 'cerebro', 'musculo', 'lengua']].mean(axis=1)
df_expresion['expresion_maxima'] = df_expresion[['higado', 'intestino', 'tejido_adiposo', 'cerebro', 'musculo', 'lengua']].max(axis=1)
df_expresion['tejido_max_expresion'] = df_expresion[['higado', 'intestino', 'tejido_adiposo', 'cerebro', 'musculo', 'lengua']].idxmax(axis=1)

print("\n📈 TOP 5 GENES CON MAYOR EXPRESIÓN PROMEDIO:")
top_genes = df_expresion.nlargest(5, 'expresion_promedio')[['gen', 'expresion_promedio', 'tejido_max_expresion']]
for _, row in top_genes.iterrows():
    print(f"   • {row['gen']}: {row['expresion_promedio']:.1f} TPM (máx en {row['tejido_max_expresion']})")

# 2. Análisis por tejido
print("\n🎯 TEJIDOS CON MAYOR EXPRESIÓN ESPECÍFICA:")
tejidos = ['higado', 'intestino', 'tejido_adiposo', 'cerebro', 'musculo', 'lengua']
for tejido in tejidos:
    gen_max = df_expresion.loc[df_expresion[tejido].idxmax(), 'gen']
    valor_max = df_expresion[tejido].max()
    print(f"   • {tejido.title()}: {gen_max} ({valor_max:.1f} TPM)")

# 3. Análisis por pathway
print("\n🧪 DISTRIBUCIÓN POR PATHWAY BIOLÓGICO:")
pathway_counts = df_expresion['pathway'].value_counts()
for pathway, count in pathway_counts.items():
    genes_pathway = df_expresion[df_expresion['pathway'] == pathway]['gen'].tolist()
    print(f"   • {pathway}: {count} genes → {', '.join(genes_pathway)}")

# ============================================================================
# VISUALIZACIONES
# ============================================================================

print("\n" + "=" * 70)
print("📊 GENERANDO VISUALIZACIONES")
print("=" * 70)

# Configurar el estilo de los gráficos
plt.style.use('default')
sns.set_palette("husl")

# 1. Heatmap de expresión génica
fig, axes = plt.subplots(2, 2, figsize=(20, 16))
fig.suptitle('PERFILES DE EXPRESIÓN GÉNICA - GENES NUTRIGENÉTICOS', fontsize=16, fontweight='bold')

# Heatmap
datos_heatmap = df_expresion[['higado', 'intestino', 'tejido_adiposo', 'cerebro', 'musculo', 'lengua']]
datos_heatmap.index = df_expresion['gen']

sns.heatmap(datos_heatmap, annot=True, fmt='.1f', cmap='YlOrRd', ax=axes[0,0], cbar_kws={'label': 'TPM'})
axes[0,0].set_title('Heatmap de Expresión Génica por Tejido', fontweight='bold')
axes[0,0].set_ylabel('Gen')

# 2. Gráfico de barras - Expresión promedio por pathway
expresion_por_pathway = df_expresion.groupby('pathway')['expresion_promedio'].mean().sort_values(ascending=False)
axes[0,1].barh(range(len(expresion_por_pathway)), expresion_por_pathway.values, color='lightblue')
axes[0,1].set_yticks(range(len(expresion_por_pathway)))
axes[0,1].set_yticklabels(expresion_por_pathway.index, fontsize=9)
axes[0,1].set_title('Expresión Promedio por Pathway', fontweight='bold')
axes[0,1].set_xlabel('TPM Promedio')

# 3. Gráfico de dispersión - Especificidad tisular
# Calcular índice de especificidad (máx/avg)
df_expresion['indice_especificidad'] = df_expresion['expresion_maxima'] / df_expresion['expresion_promedio']

scatter = axes[1,0].scatter(df_expresion['expresion_promedio'], 
                           df_expresion['indice_especificidad'],
                           s=100, alpha=0.7, c=range(len(df_expresion)), cmap='viridis')

axes[1,0].set_xlabel('Expresión Promedio (TPM)')
axes[1,0].set_ylabel('Índice de Especificidad Tisular')
axes[1,0].set_title('Especificidad vs Expresión General', fontweight='bold')

# Añadir etiquetas de genes
for i, row in df_expresion.iterrows():
    axes[1,0].annotate(row['gen'], (row['expresion_promedio'], row['indice_especificidad']), 
                      xytext=(5, 5), textcoords='offset points', fontsize=8)

# 4. Gráfico de tejidos principales
tejidos_totales = df_expresion[['higado', 'intestino', 'tejido_adiposo', 'cerebro', 'musculo', 'lengua']].sum()
axes[1,1].pie(tejidos_totales.values, labels=tejidos_totales.index, autopct='%1.1f%%', startangle=90)
axes[1,1].set_title('Distribución de Expresión por Tejido', fontweight='bold')

plt.tight_layout()
plt.savefig('expresion_genica_nutrigenetica.png', dpi=300, bbox_inches='tight')
print("✅ Visualización guardada: expresion_genica_nutrigenetica.png")

# ============================================================================
# ANÁLISIS DE IMPLICACIONES NUTRIGENÉTICAS
# ============================================================================

print("\n" + "=" * 70)
print("🍎 IMPLICACIONES NUTRIGENÉTICAS BASADAS EN EXPRESIÓN")
print("=" * 70)

# Identificar genes con expresión específica en tejidos metabólicos
genes_metabolismo_hepatico = df_expresion[
    (df_expresion['higado'] > 20) & 
    (df_expresion['pathway'].str.contains('lípidos|colesterol'))
]

genes_absorcion_intestinal = df_expresion[
    (df_expresion['intestino'] > 25) & 
    (df_expresion['pathway'].str.contains('lípidos|absorción|digestión'))
]

genes_regulacion_apetito = df_expresion[
    (df_expresion['cerebro'] > 20) & 
    (df_expresion['pathway'].str.contains('Neurotransmisión|Regulación'))
]

print("\n🎯 GENES CLAVE POR FUNCIÓN METABÓLICA:")

if len(genes_metabolismo_hepatico) > 0:
    print(f"\n   🔬 METABOLISMO HEPÁTICO (expresión >20 TPM en hígado):")
    for _, row in genes_metabolismo_hepatico.iterrows():
        print(f"      • {row['gen']}: {row['funcion']} ({row['higado']} TPM)")

if len(genes_absorcion_intestinal) > 0:
    print(f"\n   🍽️  ABSORCIÓN INTESTINAL (expresión >25 TPM en intestino):")
    for _, row in genes_absorcion_intestinal.iterrows():
        print(f"      • {row['gen']}: {row['funcion']} ({row['intestino']} TPM)")

if len(genes_regulacion_apetito) > 0:
    print(f"\n   🧠 REGULACIÓN CENTRAL DEL APETITO (expresión >20 TPM en cerebro):")
    for _, row in genes_regulacion_apetito.iterrows():
        print(f"      • {row['gen']}: {row['funcion']} ({row['cerebro']} TPM)")

# ============================================================================
# GUARDAR RESULTADOS
# ============================================================================

print("\n" + "=" * 70)
print("💾 GUARDANDO RESULTADOS")
print("=" * 70)

# Guardar dataset completo
df_expresion.to_csv('expresion_genica_nutrigenetica.csv', index=False, encoding='utf-8')
print("✅ Dataset de expresión guardado: expresion_genica_nutrigenetica.csv")

# Crear reporte resumido
reporte_expresion = df_expresion[['gen', 'funcion', 'pathway', 'expresion_promedio', 'tejido_max_expresion', 'expresion_maxima']]
reporte_expresion = reporte_expresion.sort_values('expresion_promedio', ascending=False)
reporte_expresion.to_csv('reporte_expresion_genica.csv', index=False, encoding='utf-8')
print("✅ Reporte de expresión guardado: reporte_expresion_genica.csv")

# ============================================================================
# RESUMEN FINAL
# ============================================================================

print("\n" + "=" * 70)
print("📋 RESUMEN EJECUTIVO - EXPRESIÓN GÉNICA")
print("=" * 70)

print(f"""
🎯 HALLAZGOS PRINCIPALES:

1. 📊 DISTRIBUCIÓN DE EXPRESIÓN:
   • Genes con mayor expresión general: {', '.join(top_genes['gen'].head(3).tolist())}
   • Tejido con mayor expresión global: {tejidos_totales.idxmax()} ({tejidos_totales.max():.0f} TPM total)

2. 🧪 ESPECIFICIDAD TISULAR:
   • Genes más específicos: {', '.join(df_expresion.nlargest(3, 'indice_especificidad')['gen'].tolist())}
   • Genes más ubiquitarios: {', '.join(df_expresion.nsmallest(3, 'indice_especificidad')['gen'].tolist())}

3. 🍎 IMPLICACIONES NUTRIGENÉTICAS:
   • Metabolismo hepático: {len(genes_metabolismo_hepatico)} genes clave
   • Absorción intestinal: {len(genes_absorcion_intestinal)} genes clave  
   • Regulación apetito: {len(genes_regulacion_apetito)} genes clave

4. 🔬 PATHWAYS REPRESENTADOS:
   • Metabolismo lípidos: {len(df_expresion[df_expresion['pathway'].str.contains('lípidos')])} genes
   • Digestión/absorción: {len(df_expresion[df_expresion['pathway'].str.contains('absorción|digestión')])} genes
   • Regulación energética: {len(df_expresion[df_expresion['pathway'].str.contains('Regulación|Neurotransmisión')])} genes

📈 INTERPRETACIÓN:
   Los patrones de expresión revelan especialización tisular que explica 
   las funciones específicas de cada gen en procesos nutrigenéticos.
""")

print("\n" + "=" * 70)
print("🎉 ANÁLISIS DE EXPRESIÓN GÉNICA COMPLETADO!")
print("=" * 70)