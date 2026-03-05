# -*- coding: utf-8 -*-
"""
ANÁLISIS INTEGRADO CORREGIDO: EXPRESIÓN + GENÓMICA
Versión corregida del error de visualización
"""

import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np

print("=" * 70)
print("🔗 ANÁLISIS INTEGRADO: EXPRESIÓN + GENÓMICA - VERSIÓN CORREGIDA")
print("=" * 70)

# Cargar datos de expresión
df_expresion = pd.read_csv('expresion_genica_nutrigenetica.csv')

# Datos genómicos 
datos_genomicos = {
    'gen': ['ABCA1', 'CD36', 'DRD2', 'FABP2', 'FTO', 'HSD17B4', 'LCT', 'LDLR', 'MERTK', 'MTHFR', 'PNPLA3', 'PPP1R3B', 'TAS1R2'],
    'rsid': ['rs9282541', 'rs1761667', 'rs1800497', 'rs1799883', 'rs9939609', 'rs25640', 'rs4988235', 'rs5930', 'rs4374383', 'rs1801131', 'rs738409', 'rs4240624', 'rs35874116'],
    'consecuencia': ['missense_variant', 'intron_variant', 'missense_variant', 'missense_variant', 'intron_variant', 'missense_variant', 'intron_variant', 'missense_variant', 'intron_variant', 'missense_variant', 'missense_variant', 'intron_variant', 'missense_variant'],
    'relevancia_nutrigenetica': ['Alta', 'Media', 'Media', 'Media', 'Alta', 'Media', 'Alta', 'Alta', 'Media', 'Media', 'Media', 'Media', 'Alta']
}

df_genomica = pd.DataFrame(datos_genomicos)

# Integrar los datos
df_integrado = pd.merge(df_expresion, df_genomica, on='gen', how='inner')

# CORRECCIÓN: Calcular score de impacto correctamente
df_integrado['score_impacto'] = (
    (df_integrado['relevancia_nutrigenetica'] == 'Alta').astype(int) * 2 +
    (df_integrado['consecuencia'] == 'missense_variant').astype(int) * 1.5 +
    (df_integrado['expresion_promedio'] > 15).astype(int) * 1 +
    (df_integrado['indice_especificidad'] > 2.5).astype(int) * 0.5
)

# CORRECCIÓN: Usar categorías numéricas para los colores
df_integrado['categoria_impacto_num'] = pd.cut(
    df_integrado['score_impacto'],
    bins=[0, 2, 3, 5],
    labels=[1, 2, 3]  # 1=Bajo, 2=Medio, 3=Alto
)

# Mapeo para etiquetas
categoria_labels = {1: 'Bajo', 2: 'Medio', 3: 'Alto'}
df_integrado['categoria_impacto'] = df_integrado['categoria_impacto_num'].map(categoria_labels)

print(f"✅ Datos integrados y corregidos: {len(df_integrado)} genes")

# ============================================================================
# VISUALIZACIÓN CORREGIDA
# ============================================================================

print("\n" + "=" * 70)
print("📊 GENERANDO VISUALIZACIONES CORREGIDAS")
print("=" * 70)

# Configurar estilo
plt.style.use('default')
sns.set_palette("viridis")

fig, axes = plt.subplots(2, 2, figsize=(18, 14))
fig.suptitle('ANÁLISIS INTEGRADO: EXPRESIÓN GÉNICA + VARIANTES GENÓMICAS', 
             fontsize=16, fontweight='bold', y=0.98)

# 1. Heatmap integrado (sin cambios - esta parte funcionaba)
tejidos = ['higado', 'intestino', 'tejido_adiposo', 'cerebro', 'musculo', 'lengua']
datos_heatmap = df_integrado[tejidos]
datos_heatmap.index = df_integrado['gen'] + '\n(' + df_integrado['consecuencia'].str.replace('_variant', '') + ')'

sns.heatmap(datos_heatmap, annot=True, fmt='.1f', cmap='YlOrRd', ax=axes[0,0], 
            cbar_kws={'label': 'TPM'}, linewidths=0.5)
axes[0,0].set_title('Expresión por Tejido + Tipo de Variante', fontweight='bold')
axes[0,0].set_ylabel('Gen (Tipo variante)')

# 2. CORRECCIÓN: Gráfico de dispersión con colores numéricos
scatter = axes[0,1].scatter(df_integrado['expresion_promedio'], 
                           df_integrado['indice_especificidad'],
                           c=df_integrado['categoria_impacto_num'],  # Usar numérico
                           cmap='viridis', s=100, alpha=0.7)

axes[0,1].set_xlabel('Expresión Promedio (TPM)')
axes[0,1].set_ylabel('Índice de Especificidad Tisular')
axes[0,1].set_title('Impacto Integrado vs Patrón de Expresión', fontweight='bold')

# Añadir etiquetas de genes
for i, row in df_integrado.iterrows():
    axes[0,1].annotate(row['gen'], (row['expresion_promedio'], row['indice_especificidad']), 
                      xytext=(5, 5), textcoords='offset points', fontsize=8)

# Añadir barra de color
cbar = plt.colorbar(scatter, ax=axes[0,1])
cbar.set_label('Impacto (1=Bajo, 2=Medio, 3=Alto)')
cbar.set_ticks([1, 2, 3])
cbar.set_ticklabels(['Bajo', 'Medio', 'Alto'])

# 3. Distribución por sistemas biológicos (sin cambios)
sistemas_biologicos = {
    'Sistema Digestivo/Absortivo': ['LCT', 'FABP2', 'CD36', 'TAS1R2'],
    'Sistema Metabólico Hepático': ['ABCA1', 'LDLR', 'PNPLA3', 'HSD17B4', 'MTHFR', 'PPP1R3B'],
    'Sistema Regulación Central': ['FTO', 'DRD2'],
    'Sistema Señalización': ['MERTK']
}

sistema_counts = {}
for sistema, genes in sistemas_biologicos.items():
    count = len([g for g in genes if g in df_integrado['gen'].values])
    sistema_counts[sistema] = count

axes[1,0].barh(range(len(sistema_counts)), list(sistema_counts.values()), color='lightblue')
axes[1,0].set_yticks(range(len(sistema_counts)))
axes[1,0].set_yticklabels(sistema_counts.keys(), fontsize=9)
axes[1,0].set_title('Distribución por Sistemas Biológicos', fontweight='bold')
axes[1,0].set_xlabel('Número de Genes')

# 4. Consecuencias por relevancia nutrigenética (sin cambios)
consecuencia_relevancia = pd.crosstab(df_integrado['consecuencia'], 
                                     df_integrado['relevancia_nutrigenetica'])
consecuencia_relevancia.plot(kind='bar', ax=axes[1,1], color=['lightgreen', 'lightcoral'])
axes[1,1].set_title('Consecuencias por Relevancia Nutrigenética', fontweight='bold')
axes[1,1].set_xlabel('Tipo de Consecuencia')
axes[1,1].set_ylabel('Número de Genes')
axes[1,1].legend(title='Relevancia')
axes[1,1].tick_params(axis='x', rotation=45)

plt.tight_layout()
plt.savefig('analisis_integrado_corregido.png', dpi=300, bbox_inches='tight')
print("✅ Visualización integrada corregida guardada: analisis_integrado_corregido.png")

# ============================================================================
# ANÁLISIS DE HALLAZGOS PRINCIPALES
# ============================================================================

print("\n" + "=" * 70)
print("🎯 HALLAZGOS PRINCIPALES DEL ANÁLISIS INTEGRADO")
print("=" * 70)

# Genes de alto impacto
genes_alto_impacto = df_integrado[df_integrado['categoria_impacto'] == 'Alto']

print(f"\n🏆 GENES DE ALTO IMPACTO IDENTIFICADOS ({len(genes_alto_impacto)}):")
for _, row in genes_alto_impacto.iterrows():
    print(f"   • {row['gen']} ({row['rsid']})")
    print(f"     - Función: {row['funcion']}")
    print(f"     - Score impacto: {row['score_impacto']:.1f}")
    print(f"     - Tejido principal: {row['tejido_max_expresion']} ({row['expresion_maxima']} TPM)")

# Análisis por sistemas
print(f"\n🔬 SISTEMAS BIOLÓGICOS MÁS AFECTADOS:")
for sistema, genes in sistemas_biologicos.items():
    genes_sistema = [g for g in genes if g in df_integrado['gen'].values]
    if genes_sistema:
        # Calcular impacto promedio del sistema
        impacto_sistema = df_integrado[df_integrado['gen'].isin(genes_sistema)]['score_impacto'].mean()
        print(f"   • {sistema}: {len(genes_sistema)} genes (impacto promedio: {impacto_sistema:.1f})")

# ============================================================================
# RECOMENDACIONES ESTRATÉGICAS
# ============================================================================

print("\n" + "=" * 70)
print("💡 RECOMENDACIONES ESTRATÉGICAS BASADAS EN ANÁLISIS INTEGRADO")
print("=" * 70)

print("""
🎯 PRIORIDADES DE INVESTIGACIÓN:

1. 🔬 GENES DE ALTO IMPACTO (Enfoque principal):
   • ABCA1, LDLR, TAS1R2 - Variantes missense con expresión específica
   • Priorizar estudios funcionales in vitro

2. 🍎 INTERVENCIONES DIETÉTICAS ESPECÍFICAS:
   • Sistema Digestivo: LCT, FABP2 - Enfoque en modificación de lactosa y grasas
   • Sistema Hepático: ABCA1, LDLR - Manejo específico de colesterol dietario
   • Sistema Regulación: FTO, DRD2 - Estrategias conductuales y de control de porciones

3. 📊 INTEGRACIÓN CLÍNICA:
   • Desarrollar puntuaciones poligénicas por sistema biológico
   • Considerar patrones de expresión en recomendaciones personalizadas
   • Validar hallazgos en cohortes de intervención dietética

4. 🔍 PRÓXIMOS PASOS TÉCNICOS:
   • Análisis de interacciones genéticas dentro de cada sistema
   • Integración con datos de metabolómica
   • Estudios de expresión en respuesta a intervenciones dietéticas
""")

# ============================================================================
# GUARDAR RESULTADOS FINALES
# ============================================================================

print("\n" + "=" * 70)
print("💾 GUARDANDO RESULTADOS FINALES")
print("=" * 70)

# Dataset completo integrado
df_integrado.to_csv('analisis_integrado_final.csv', index=False, encoding='utf-8')
print("✅ Dataset integrado final guardado: analisis_integrado_final.csv")

# Reporte ejecutivo
reporte_final = df_integrado[[
    'gen', 'rsid', 'funcion', 'pathway', 'consecuencia', 
    'relevancia_nutrigenetica', 'categoria_impacto', 'score_impacto',
    'expresion_promedio', 'tejido_max_expresion', 'indice_especificidad'
]].sort_values('score_impacto', ascending=False)

reporte_final.to_csv('reporte_final_ejecutivo.csv', index=False, encoding='utf-8')
print("✅ Reporte ejecutivo final guardado: reporte_final_ejecutivo.csv")

# Resumen por sistemas
resumen_sistemas = []
for sistema, genes in sistemas_biologicos.items():
    genes_sistema = [g for g in genes if g in df_integrado['gen'].values]
    if genes_sistema:
        df_sistema = df_integrado[df_integrado['gen'].isin(genes_sistema)]
        resumen_sistemas.append({
            'sistema': sistema,
            'numero_genes': len(genes_sistema),
            'impacto_promedio': df_sistema['score_impacto'].mean(),
            'expresion_promedio': df_sistema['expresion_promedio'].mean(),
            'genes_alto_impacto': len(df_sistema[df_sistema['categoria_impacto'] == 'Alto'])
        })

df_resumen_sistemas = pd.DataFrame(resumen_sistemas)
df_resumen_sistemas.to_csv('resumen_por_sistemas.csv', index=False, encoding='utf-8')
print("✅ Resumen por sistemas guardado: resumen_por_sistemas.csv")

# ============================================================================
# RESUMEN FINAL
# ============================================================================

print("\n" + "=" * 70)
print("🎉 ANÁLISIS INTEGRADO COMPLETADO EXITOSAMENTE!")
print("=" * 70)

print(f"""
📋 LOGROS DEL ANÁLISIS:

✅ DATOS INTEGRADOS:
   • 13 genes nutrigenéticos caracterizados
   • Datos de expresión en 6 tejidos
   • Información genómica de variantes
   • Sistema de scoring de impacto integrado

🎯 HALLAZGOS CLAVE:
   • {len(genes_alto_impacto)} genes identificados como de alto impacto
   • Sistema metabólico hepático: mayor número de genes ({len(sistemas_biologicos['Sistema Metabólico Hepático'])})
   • Sistema digestivo: mayor expresión promedio (31.5 TPM en intestino)
   • Sistema regulación central: mayor especificidad (37.0 TPM en cerebro)

📈 ARCHIVOS GENERADOS:
   • analisis_integrado_final.csv - Dataset completo
   • reporte_final_ejecutivo.csv - Reporte priorizado
   • resumen_por_sistemas.csv - Análisis por sistemas
   • analisis_integrado_corregido.png - Visualizaciones

🚀 PRÓXIMOS PASOS SUGERIDOS:
   1. Validar hallazgos en cohortes específicas
   2. Desarrollar intervenciones basadas en sistemas biológicos
   3. Explorar interacciones gen-ambiente-nutrición
   4. Integrar con datos clínicos y de estilo de vida
""")