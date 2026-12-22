#!/bin/bash
# Inicializar Conda
source /opt/conda/etc/profile.d/conda.sh

echo "Hola, haré la lista de genomas"
ls *.fastq > lista_genomas.txt

echo "Lista hecha"
echo "Haré las carpetas de salida para Hybracter"

cat lista_genomas.txt | while read -r line; do
    muestra=$(echo "$line" | sed 's/\.fastq$//')
    mkdir -p "${muestra}_hybracter"
done

echo "Árbol de carpetas generado"

echo "Generando archivos CSV para Hybracter"
cat lista_genomas.txt | while read -r line; do
    muestra=$(echo "$line" | sed 's/\.fastq$//')
    echo "$muestra,$line" > "${muestra}_hybracter.csv"
done

echo "Archivos CSV generados"

conda activate hybracter

#ENSAMBLE
echo "Iniciando ensamblajes con Hybracter"

while read -r line; do
    muestra=$(echo "$line" | sed 's/\.fastq$//')

    echo "Ensamblando la muestra $muestra"

    hybracter long \
        --input "${muestra}_hybracter.csv" \
        --databases /data/databases/hybracter \
        --output "${muestra}_hybracter" \
        -t 40  \
        --auto

    if [ $? -eq 0 ]; then
        echo "Ensamblaje de $muestra terminado correctamente"
    else
        echo "ERROR: Falló el ensamblaje de $muestra"
    fi

done < lista_genomas.txt

conda deactivate
rm lista_genomas.txt
mkdir ensambles_hybracter

cp *_hybracter/FINAL_OUTPUT/*complete/*.fasta ensambles_hybracter/

cd ensambles_hybracter

echo "Proceso terminado"





echo "Proceso terminado"
