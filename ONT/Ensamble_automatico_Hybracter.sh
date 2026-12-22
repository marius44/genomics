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
#############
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

mkdir ensambles_hybracter

cp *_hybracter/FINAL_OUTPUT/*complete/*.fasta ensambles_hybracter/

cd ensambles_hybracter


####
conda activate gtdbtk-2.7.1

conda env config vars set GTDBTK_DATA_PATH=/data/databases/GTDB/current
conda deactivate

conda activate gtdbtk-2.7.1

gtdbtk classify_wf --genome_dir . --out_dir taxonomy/ --cpus 35 --force --prefix SU_PREFIJO --pplacer_cpus 10 --extension fasta
# --pplacer_cpus 10 deben ser 10 para no saturar el sistema

###
mkdir quast
conda activate quast
quast.py *.fasta -o quast -t 30 --circos 
conda deactivate 

########
conda activate checkm2
mkdir checkm2
checkm2 predict --threads 43 -x fasta --force --input . --output-directory checkm2/
conda deactivate 

##########
conda activate prokka

echo "Haciendo lista de genomas "
ls *.fasta >> lista_genomas.txt


echo "Introduce el genero del organismo analizado: "
read genero
echo "El genero es: " $genero
fasta_DIR=.

# Usamos un bucle while. Toma los las lineas de la lista generada en y da la orden.
# Entre comillas la orden solo toma el nombre y se lo pega a algo, funciona bien para nombrar archivos generados.
# Sin comillas queda como input directamente para el comando.
cat lista_genomas.txt | while read line;do
    echo "procesando " $line
    prokka "$line" --outdir $genero --prefix "$line" --force --cpus 40
    echo "Listo, ya quedó anotado " $line
done

echo "Se anotaron todos sus genomas."

conda deactivate

###############
# Pedimos al usuario que ingrese el archivo para hacer metricas
chmod -R 777 $genero
cd $genero

#### HAY QUE CAMBIAR PERMISOS DE LA CARPETA QUE GENERA; LO HACE POR DOCKER
echo "Se calculan las metricas de: " *.gbk

# localizar ribosomales
echo "Numero de ribosomales" >> metricas.txt
grep -E "S ribosomal RNA" *.gbk | grep -v -E -c "note=\"aligned only" >> metricas.txt

echo "5S rRNA" >> metricas.txt
grep -c "product=\"5S ribosomal RNA" *.gbk >> metricas.txt

echo "16s rRNA" >> metricas.txt
grep -c "product=\"16S ribosomal RNA" *.gbk >> metricas.txt

echo "23s rRNA" >> metricas.txt
grep -c "product=\"23S ribosomal RNA" *.gbk >> metricas.txt
echo " " >> metricas.txt

# CDS
echo "Numero de CDS" >> metricas.txt
grep -c "CDS             " *.gbk >> metricas.txt
echo " " >> metricas.txt

# Contigs
echo "Numero de contigs" >> metricas.txt
grep -c "LOCUS" *.gbk >> metricas.txt
echo " " >> metricas.txt

# Metricas de ensamble
#echo "Calidad de ensamble" >> metricas.txt
#more ../quast/report.txt >> metricas.txt
#######
rm lista_genomas.txt
echo "Proceso terminado"
