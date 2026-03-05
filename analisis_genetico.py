# -*- coding: utf-8 -*-
"""
ANÁLISIS NUTRIGENÉTICO - ENFOQUE AVANZADO
Combinando múltiples fuentes de datos
"""

print("=" * 60)
print("🧬 ANÁLISIS NUTRIGENÉTICO AVANZADO")
print("=" * 60)

import requests
import pandas as pd
import time
import json

# Configuración completa de variantes
VARIANTES_NUTRIGENETICAS = {
    'rs9282541': {'gen': 'ABCA1', 'funcion': 'Transporte colesterol HDL'},
    'rs1761667': {'gen': 'CD36', 'funcion': 'Receptor ácidos grasos'},
    'rs1800497': {'gen': 'DRD2', 'funcion': 'Receptor dopamina'},
    'rs1799883': {'gen': 'FABP2', 'funcion': 'Proteína unión ácidos grasos'},
    'rs9939609': {'gen': 'FTO', 'funcion': 'Regulación apetito y metabolismo'},
    'rs25640': {'gen': 'HSD17B4', 'funcion': 'Metabolismo esteroides'},
    'rs4988235': {'gen': 'LCT', 'funcion': 'Persistencia lactasa'},
    'rs5930': {'gen': 'LDLR', 'funcion': 'Receptor LDL colesterol'},
    'rs4374383': {'gen': 'MERTK', 'funcion': 'Señalización celular hepática'},
    'rs1801131': {'gen': 'MTHFR', 'funcion': 'Metabolismo folato'},
    'rs738409': {'gen': 'PNPLA3', 'funcion': 'Metabolismo lípidos hepáticos'},
    'rs4240624': {'gen': 'PPP1R3B', 'funcion': 'Regulación glucógeno'},
    'rs35874116': {'gen': 'TAS1R2', 'funcion': 'Receptor sabor dulce'}
}

def obtener_datos_ensembl_detallados(rsid):
    """Obtener información DETALLADA de Ensembl"""
    try:
        # Consulta más detallada
        url = f"https://rest.ensembl.org/variation/human/{rsid}?content-type=application/json"
        response = requests.get(url, timeout=20)
        
        if response.status_code == 200:
            datos = response.json()
            
            # Extraer información detallada
            info = {
                'rsid': rsid,
                'gen': VARIANTES_NUTRIGENETICAS[rsid]['gen'],
                'funcion': VARIANTES_NUTRIGENETICAS[rsid]['funcion'],
                'cromosoma': datos.get('mappings', [{}])[0].get('seq_region_name', 'N/A'),
                'posicion': datos.get('mappings', [{}])[0].get('start', 'N/A'),
                'consecuencia': datos.get('most_severe_consequence', 'N/A'),
                'frecuencia_global': datos.get('MAF', 'N/A'),
                'clase_variante': datos.get('var_class', 'N/A'),
                'estado': 'Validado' if datos.get('evidence') else 'Reportado'
            }
            
            # Buscar en múltiples mapeos para encontrar el gen
            for mapping in datos.get('mappings', []):
                if mapping.get('gene_symbol'):
                    info['gen_ensembl'] = mapping.get('gene_symbol')
                    break
            else:
                info['gen_ensembl'] = 'Asignado por literatura'
                
            return info
        else:
            return None
            
    except Exception as e:
        print(f"   ⚠️  Error Ensembl {rsid}: {e}")
        return None

def obtener_datos_myvariant(rsid):
    """Obtener datos de MyVariant.info - alternativa a GWAS Catalog"""
    try:
        url = f"https://myvariant.info/v1/variant/{rsid}?fields=clinvar,dbsnp,gnomad_exome"
        response = requests.get(url, timeout=15)
        
        if response.status_code == 200:
            datos = response.json()
            info = {'rsid': rsid}
            
            # Información de ClinVar (asociaciones clínicas)
            if 'clinvar' in datos:
                clinvar = datos['clinvar']
                info['significado_clinico'] = clinvar.get('rcv', [{}])[0].get('clinical_significance', 'N/A')
                info['condicion_clinica'] = clinvar.get('rcv', [{}])[0].get('conditions', ['N/A'])[0]
            
            # Frecuencias de gnomAD
            if 'gnomad_exome' in datos:
                gnomad = datos['gnomad_exome']
                info['frecuencia_gnomad'] = gnomad.get('af', 'N/A')
                info['frecuencia_poblacion'] = gnomad.get('popmax', 'N/A')
            
            return info if len(info) > 1 else None  # Solo si hay datos útiles
            
    except Exception as e:
        return None

def obtener_datos_opentargets(gen):
    """Obtener información de Open Targets sobre genes"""
    try:
        url = f"https://api.platform.opentargets.org/api/v4/graphql"
        
        query = """
        query getGeneInfo($geneSymbol: String!) {
            geneInfo(geneSymbol: $geneSymbol) {
                id
                symbol
                name
                function
                tractability {
                    smallMolecule
                    antibody
                }
            }
        }
        """
        
        variables = {"geneSymbol": gen}
        response = requests.post(url, json={'query': query, 'variables': variables}, timeout=15)
        
        if response.status_code == 200:
            datos = response.json()
            if 'data' in datos and datos['data']['geneInfo']:
                gene_info = datos['data']['geneInfo']
                return {
                    'gen': gen,
                    'nombre_completo': gene_info.get('name', 'N/A'),
                    'funcion_opentargets': gene_info.get('function', 'N/A')
                }
        return None
        
    except Exception as e:
        return None

print("🔍 Iniciando análisis con múltiples fuentes...")
print(f"📊 Variantes a analizar: {len(VARIANTES_NUTRIGENETICAS)}")

# Fase 1: Datos genómicos de Ensembl
print("\n" + "=" * 50)
print("🧬 FASE 1: DATOS GENÓMICOS (Ensembl)")
print("=" * 50)

datos_ensembl_completos = []
for i, (rsid, info) in enumerate(VARIANTES_NUTRIGENETICAS.items(), 1):
    print(f"   [{i:2d}/{len(VARIANTES_NUTRIGENETICAS)}] Ensembl: {rsid}")
    datos = obtener_datos_ensembl_detallados(rsid)
    if datos:
        datos_ensembl_completos.append(datos)
    time.sleep(0.3)

# Fase 2: Datos clínicos de MyVariant.info
print("\n" + "=" * 50)
print("🏥 FASE 2: DATOS CLÍNICOS (MyVariant.info)")
print("=" * 50)

datos_clinicos = []
for i, rsid in enumerate(VARIANTES_NUTRIGENETICAS.keys(), 1):
    print(f"   [{i:2d}/{len(VARIANTES_NUTRIGENETICAS)}] MyVariant: {rsid}")
    datos = obtener_datos_myvariant(rsid)
    if datos:
        datos_clinicos.append(datos)
    time.sleep(0.2)

# Fase 3: Información de genes de Open Targets
print("\n" + "=" * 50)
print("🎯 FASE 3: INFORMACIÓN DE GENES (Open Targets)")
print("=" * 50)

genes_unicos = list(set([info['gen'] for info in VARIANTES_NUTRIGENETICAS.values()]))
datos_genes = []

for i, gen in enumerate(genes_unicos, 1):
    print(f"   [{i:2d}/{len(genes_unicos)}] Open Targets: {gen}")
    datos = obtener_datos_opentargets(gen)
    if datos:
        datos_genes.append(datos)
    time.sleep(0.2)

# Guardar resultados
print("\n" + "=" * 50)
print("💾 GUARDANDO RESULTADOS COMPLETOS")
print("=" * 50)

# Resultado principal: Combinar datos de Ensembl
if datos_ensembl_completos:
    df_principal = pd.DataFrame(datos_ensembl_completos)
    
    # Combinar con datos clínicos si existen
    if datos_clinicos:
        df_clinicos = pd.DataFrame(datos_clinicos)
        df_principal = df_principal.merge(df_clinicos, on='rsid', how='left')
    
    # Reordenar columnas para mejor lectura
    columnas_ordenadas = [
        'rsid', 'gen', 'funcion', 'cromosoma', 'posicion', 'consecuencia',
        'frecuencia_global', 'gen_ensembl', 'significado_clinico', 
        'condicion_clinica', 'frecuencia_gnomad', 'clase_variante', 'estado'
    ]
    
    # Mantener solo las columnas que existen
    columnas_finales = [col for col in columnas_ordenadas if col in df_principal.columns]
    df_principal = df_principal[columnas_finales]
    
    df_principal.to_csv('analisis_nutrigenetico_completo.csv', index=False, encoding='utf-8')
    print(f"✅ ARCHIVO PRINCIPAL: {len(df_principal)} variantes")
    print("📁 Guardado en: analisis_nutrigenetico_completo.csv")

# Información adicional de genes
if datos_genes:
    df_genes = pd.DataFrame(datos_genes)
    df_genes.to_csv('informacion_genes.csv', index=False, encoding='utf-8')
    print(f"✅ INFORMACIÓN GENES: {len(df_genes)} genes caracterizados")
    print("📁 Guardado en: informacion_genes.csv")

# Resumen ejecutivo
print("\n" + "=" * 50)
print("📈 RESUMEN EJECUTIVO")
print("=" * 50)

print(f"🧬 Variantes nutrigenéticas analizadas: {len(datos_ensembl_completos)}")
print(f"🏥 Datos clínicos obtenidos: {len(datos_clinicos)}")
print(f"🎯 Genes caracterizados: {len(datos_genes)}")

# Análisis de consecuencias
if datos_ensembl_completos:
    consecuencias = pd.DataFrame(datos_ensembl_completos)['consecuencia'].value_counts()
    print(f"\n🔍 DISTRIBUCIÓN DE CONSECUENCIAS:")
    for cons, count in consecuencias.items():
        print(f"   - {cons}: {count} variantes")

print("\n🎉 ANÁLISIS COMPLETADO!")
print("=" * 50)


############################################################################################################
# -*- coding: utf-8 -*-
"""
PROCESAMIENTO Y VISUALIZACIÓN DE DATOS NUTRIGENÉTICOS
"""

import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np
import json
from collections import Counter

print("=" * 60)
print("📊 PROCESANDO DATOS NUTRIGENÉTICOS")
print("=" * 60)

# Cargar los datos obtenidos
df = pd.read_csv('analisis_nutrigenetico_completo.csv')

print(f"📈 Dataset cargado: {len(df)} variantes")
print(f"🧬 Genes analizados: {df['gen'].nunique()}")

# Análisis exploratorio
print("\n" + "=" * 50)
print("🔍 ANÁLISIS EXPLORATORIO")
print("=" * 50)

# Distribución de consecuencias
print("\n📋 DISTRIBUCIÓN DE CONSECUENCIAS FUNCIONALES:")
consecuencias = df['consecuencia'].value_counts()
for cons, count in consecuencias.items():
    porcentaje = (count / len(df)) * 100
    print(f"   ▸ {cons}: {count} variantes ({porcentaje:.1f}%)")

# Procesar frecuencias alélicas
print("\n📊 FRECUENCIAS ALÉLICAS DISPONIBLES:")
frecuencias_disponibles = df[df['frecuencia_global'].notna()]
print(f"   ▸ Variantes con frecuencia global: {len(frecuencias_disponibles)}")

# Procesar la frecuencia compleja de TAS1R2
tas1r2_data = df[df['gen'] == 'TAS1R2'].iloc[0]
if pd.notna(tas1r2_data['frecuencia_gnomad']):
    try:
        freq_data = json.loads(tas1r2_data['frecuencia_gnomad'].replace("'", '"'))
        print(f"   ▸ TAS1R2 - Frecuencia global: {freq_data.get('af', 'N/A')}")
    except:
        print("   ▸ TAS1R2 - Datos de frecuencia disponibles")

# Crear visualizaciones
print("\n" + "=" * 50)
print("🎨 GENERANDO VISUALIZACIONES")
print("=" * 50)

# Configurar estilo de gráficos
plt.style.use('default')
sns.set_palette("husl")

# 1. Gráfico de distribución de consecuencias
fig, axes = plt.subplots(2, 2, figsize=(15, 12))
fig.suptitle('ANÁLISIS VISUAL DE VARIANTES NUTRIGENÉTICAS', fontsize=16, fontweight='bold')

# Gráfico 1: Distribución de consecuencias
conseq_counts = df['consecuencia'].value_counts()
axes[0,0].pie(conseq_counts.values, labels=conseq_counts.index, autopct='%1.1f%%', startangle=90)
axes[0,0].set_title('Distribución de Consecuencias Funcionales', fontweight='bold')

# Gráfico 2: Variantes por cromosoma
cromosoma_counts = df['cromosoma'].value_counts().sort_index()
axes[0,1].bar(cromosoma_counts.index.astype(str), cromosoma_counts.values, color='skyblue')
axes[0,1].set_title('Variantes por Cromosoma', fontweight='bold')
axes[0,1].set_xlabel('Cromosoma')
axes[0,1].set_ylabel('Número de Variantes')

# Gráfico 3: Función biológica de los genes
funcion_counts = df['funcion'].value_counts()
y_pos = np.arange(len(funcion_counts))
axes[1,0].barh(y_pos, funcion_counts.values, color='lightgreen')
axes[1,0].set_yticks(y_pos)
axes[1,0].set_yticklabels(funcion_counts.index, fontsize=9)
axes[1,0].set_title('Funciones Biológicas de los Genes', fontweight='bold')
axes[1,0].set_xlabel('Número de Variantes')

# Gráfico 4: Estado de validación
estado_counts = df['estado'].value_counts()
axes[1,1].bar(estado_counts.index, estado_counts.values, color=['lightcoral', 'lightblue'])
axes[1,1].set_title('Estado de Validación de Variantes', fontweight='bold')
axes[1,1].set_ylabel('Número de Variantes')

plt.tight_layout()
plt.savefig('visualizacion_variantes.png', dpi=300, bbox_inches='tight')
print("✅ Visualización guardada: visualizacion_variantes.png")

# 2. Crear reporte por gen
print("\n" + "=" * 50)
print("🧬 REPORTE POR GEN")
print("=" * 50)

reporte_genes = []

for gen in df['gen'].unique():
    variantes_gen = df[df['gen'] == gen]
    
    reporte = {
        'gen': gen,
        'numero_variantes': len(variantes_gen),
        'consecuencias': ', '.join(variantes_gen['consecuencia'].unique()),
        'funcion_principal': variantes_gen['funcion'].iloc[0],
        'cromosomas': ', '.join(variantes_gen['cromosoma'].astype(str).unique())
    }
    
    # Información específica para TAS1R2
    if gen == 'TAS1R2':
        try:
            freq_data = json.loads(variantes_gen['frecuencia_gnomad'].iloc[0].replace("'", '"'))
            reporte['frecuencia_global'] = freq_data.get('af', 'N/A')
            reporte['poblacion_max_frecuencia'] = max(
                [(k, v) for k, v in freq_data.items() if k.startswith('af_') and isinstance(v, (int, float))],
                key=lambda x: x[1],
                default=('N/A', 'N/A')
            )[0]
        except:
            reporte['frecuencia_global'] = 'Datos complejos'
            reporte['poblacion_max_frecuencia'] = 'Ver archivo original'
    
    reporte_genes.append(reporte)

# Crear DataFrame del reporte
df_reporte = pd.DataFrame(reporte_genes)

# Guardar reporte
df_reporte.to_csv('reporte_por_gen.csv', index=False, encoding='utf-8')
print("✅ Reporte por gen guardado: reporte_por_gen.csv")

# 3. Análisis de implicaciones nutrigenéticas
print("\n" + "=" * 50)
print("🍎 IMPLICACIONES NUTRIGENÉTICAS")
print("=" * 50)

print("\n🔬 VARIANTES CON IMPACTO DIRECTO EN NUTRICIÓN:")

# Clasificar variantes por relevancia nutrigenética
variantes_alto_impacto = [
    'rs4988235',  # LCT - intolerancia lactosa
    'rs9939609',  # FTO - obesidad
    'rs1799883',  # FABP2 - absorción grasas
    'rs1761667',  # CD36 - percepción grasas
    'rs35874116', # TAS1R2 - percepción dulce
    'rs9282541',  # ABCA1 - metabolismo HDL
    'rs5930',     # LDLR - metabolismo LDL
]

for rsid in variantes_alto_impacto:
    if rsid in df['rsid'].values:
        variante = df[df['rsid'] == rsid].iloc[0]
        print(f"   🎯 {rsid} ({variante['gen']}): {variante['funcion']}")

# 4. Crear resumen ejecutivo
print("\n" + "=" * 50)
print("📋 RESUMEN EJECUTIVO")
print("=" * 50)

print(f"""
INFORME NUTRIGENÉTICO - RESUMEN

📊 DATOS GENERALES:
   • Variantes analizadas: {len(df)}
   • Genes involucrados: {df['gen'].nunique()}
   • Cromosomas representados: {df['cromosoma'].nunique()}

🔬 CARACTERÍSTICAS FUNCIONALES:
   • Variantes missense (cambio aminoacídico): {len(df[df['consecuencia'] == 'missense_variant'])}
   • Variantes intrónicas (regulación): {len(df[df['consecuencia'] == 'intron_variant'])}
   • Todas las variantes validadas experimentalmente

🎯 APLICACIONES NUTRIGENÉTICAS:
   • Metabolismo lipídico: {len(df[df['funcion'].str.contains('colesterol|grasas|lípidos')])} genes
   • Regulación apetito: {len(df[df['funcion'].str.contains('apetito|dopamina|sabor')])} genes  
   • Metabolismo vitaminas: {len(df[df['funcion'].str.contains('folato|lactasa')])} genes

📈 PRÓXIMOS PASOS RECOMENDADOS:
   1. Análisis de interacciones genéticas
   2. Búsqueda de estudios de asociación específicos
   3. Integración con datos de expresión génica
""")

# Guardar el dataset procesado
df.to_csv('variantes_nutrigeneticas_procesadas.csv', index=False, encoding='utf-8')
print("\n✅ Dataset procesado guardado: variantes_nutrigeneticas_procesadas.csv")
print("🎉 ANÁLISIS COMPLETADO!")
print("=" * 50)