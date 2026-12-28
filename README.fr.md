[🇬🇧 English](README.md) · [🇫🇷 Français](README.fr.md)

# MAGNET-Q

Prototype indépendant (Python/Dash) pour explorer la curation manuelle de génomes assemblés par métagénomique (MAGs). Il estime rapidement la complétude et la contamination d’un bin à partir de gènes marqueurs, permet d’examiner l’effet estimé du retrait de contigs avant validation, conserve un historique annulable dans SQLite et propose des exports.

[![Python](https://img.shields.io/badge/Python-3.x-3776AB?logo=python&logoColor=white)](https://www.python.org/) [![Dash](https://img.shields.io/badge/Dash-application_interactive-008DE4)](https://dash.plotly.com/) [![Plotly](https://img.shields.io/badge/Plotly-visualisation-3F4F75?logo=plotly&logoColor=white)](https://plotly.com/) [![SQLite](https://img.shields.io/badge/SQLite-historique-003B57?logo=sqlite&logoColor=white)](https://sqlite.org/) [![HMMER](https://img.shields.io/badge/HMMER-recherche_de_marqueurs-444444)](http://hmmer.org/)

**Positionnement :** estimation de qualité de MAG par marqueurs, revue interactive des contigs, historique de curation annulable et exports. La validation reste limitée à l’échantillon et aux bins documentés.

> Il s’agit d’une exploration indépendante : ce dépôt n’est ni un remplacement ni une copie de MAGNET (LABGeM/Genoscope). L’auteur ne prétend pas connaître le code de MAGNET.

## Architecture

```mermaid
flowchart TD
  A[Assemblage FASTA + bins MAG] --> B[Préparation des entrées]
  C[Profils HMM + seuils] --> D[Détection des marqueurs<br/>Prodigal · HMMER]
  B --> D
  D --> E[Estimation complétude / contamination]
  E --> F[Interface Dash de curation]
  F --> G[Décisions conserver / retirer les contigs]
  G --> H[(Historique SQLite annulable)]
  G --> I[Rapports avant / après et exports]
  I --> J[Validation externe<br/>CheckM / CheckM2]
```

## Données

Le projet utilise des bins MetaBAT2 publics et réels de l’échantillon ERR2231567 (fermentation du café), disponibles sur Zenodo, enregistrement 7845138. Consulter cette page pour les auteurs et la licence.

L’assemblage est reconstruit en concaténant les contigs des bins ; les contigs non classés sont donc absents. Aucun fichier de couverture n’étant disponible, seule la vue « Composition » (fréquences tétranucléotidiques et PCA) est utilisée.

## Reproduire

Installer les outils marqueurs et dépendances Python :

    conda install -c conda-forge -c bioconda prodigal hmmer
    pip install dash plotly pandas numpy
    cd magnet_q
    bash get_markers.sh
    bash get_coffee_demo.sh

Préparer les données et lancer l’interface :

    python prepare_data.py --assembly coffee/assembly.fa --bins coffee/bins --hmm real/bacteria_markers.hmm --cutoffs real/bacteria_odb10/scores_cutoff --cutoff-factor 0.3 --threads 4
    python app.py

Ouvrir http://127.0.0.1:8050 et examiner/curer le bin 5. Le rapport avant/après est produit avec python report.py 5. Le dépôt documente également un environnement CheckM2 séparé et ses commandes de validation.

## Résultats et validation

La comparaison documentée porte sur **7 bins provenant d’un seul échantillon**. Sur les bins d’origine, les erreurs absolues moyennes par rapport à CheckM (en points de pourcentage) sont :

| Facteur appliqué aux seuils BUSCO | Complétude | Contamination |
|---:|---:|---:|
| 0 (aucun filtre) | 4,1 | 4,7 |
| 0,3 (réglage retenu) | 3,7 | 3,4 |
| 0,5 | 3,1 | 3,9 |
| 0,7 | 3,7 | 4,6 |
| 1 (seuils BUSCO) | 4,5 | 5,1 |

Le facteur 0,3 a été choisi en comparant l’outil à CheckM sur ces mêmes sept bins. Ce réglage est donc optimiste et n’a pas été validé sur un autre jeu de données.

Pour le bin 5 curé (4 142 contigs / 12,85 Mb avant ; 3 195 contigs / 9,83 Mb après ; 947 contigs retirés, soit 23 %), la contamination mesurée par CheckM2 est passée de 243,5 % à 56,9 %, tandis que l’estimation de l’outil est passée de 53,2 % à 29,8 %. La complétude CheckM2 est restée à 100 %. Les six autres bins sont restés identiques dans CheckM2.

## Limites

- Un seul bin a été curé par un seul curateur (l’auteur), sans groupe témoin dépourvu du panneau qualité.
- Le bin 5 reste fortement contaminé après curation (56,9 % selon CheckM2).
- L’outil sous-estime sa contamination : il indique une direction de changement, pas son ampleur.
- CheckM et CheckM2 divergent fortement pour ce bin avant curation.
- Un marqueur dupliqué révèle un conflit entre contigs, mais n’identifie pas le contig incorrect.
- Sans données de couverture, la vue GC en fonction de la couverture ne peut pas être utilisée.

Les résultats constituent une démonstration de prototype et non une preuve de performance générale en curation de MAGs.

## Éléments de preuve et code

Le dossier preuves/ contient les rapports CheckM/CheckM2 et les tableaux de comparaison. Fichiers principaux : core.py (logique), app.py (interface), prepare_data.py (préparation des entrées), validate_checkm2.py (comparaison), report.py (bilan avant/après) et benchmark.py (données simulées de démonstration, distinctes des résultats réels ci-dessus).

## Auteur

**Mahdi Attabi** · [GitHub](https://github.com/mahdibiotech)