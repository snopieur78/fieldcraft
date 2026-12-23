# Test thermique d’un dissipateur à ailettes

Le modèle représente le dos d’une antenne verticale par forte chaleur.
Il sert à comparer les interfaces entre des modules électroniques et le dissipateur,
à examiner les températures par groupe et à contrôler le bilan des échanges.
Les dimensions, les puissances dissipées et le climat décrivent un scénario d’essai.
Les températures sont celles des solides équivalents et ne donnent pas les températures
de jonction des puces.

Le [bilan illustré](bilan/bilan.html) s’ouvre localement dans un navigateur.
Il compare le modèle à 14 canaux avec la variante à pad thermique.
Les [températures par groupe](bilan/temperatures.csv) et les
[résultats avec pad](bilan/temperatures-pad.csv) sont des exports de référence
en °C. Relancer le calcul dans FieldCraft laisse ces fichiers inchangés.

## Première utilisation

Ouvrir [test-dissipateur.fc](test-dissipateur.fc) dans FieldCraft ou lancer depuis la racine du dépôt

```sh
cargo run --locked -p fieldcraft -- examples/test-dissipateur/test-dissipateur.fc
```

1. Dans **Solve → Heat Transfer**, choisir **Midi** pour commencer par le stationnaire.
2. Afficher **Results → Temperature**. Les vues **Electronique** et **Ailettes** donnent
   les deux orientations du boîtier. Les symboles de charge sont masqués à l’ouverture
   pour dégager la vue. L’œil de **Loads & BCs** permet de les retrouver.
3. Dans **Region**, isoler **Commande**, **Amplificateurs**, **RF-06**, **Semelle**
   ou **Ailettes**. Essayer aussi **Ailette-centrale**. Garder **Range → Global**
   pour comparer les couleurs. Utiliser **Visible** pour voir les petits écarts
   à l’intérieur d’une pièce. Le bilan affiché porte sur tout le modèle.
4. Comparer **Nuit** à **Midi** pour isoler l’effet du soleil. **Banc** ajoute deux
   rails thermostatés à 45 °C au chargement de midi. Seule cette étape impose
   une température. **Cycle-24h** lance un calcul transitoire indépendant.

Dans **Results → Step**, choisir l’étape à afficher ou cliquer sur son nom
dans le dossier **Results** de l’arbre. Les vues enregistrées par le script
de calcul permettent aussi de retrouver l’orientation associée.

## Construction du modèle

Les axes X, Y, Z suivent la largeur, la profondeur et la verticale. La semelle en
aluminium mesure 360 × 12 × 600 mm. Les quinze ailettes verticales ont 4 mm
d’épaisseur, 48 mm de saillie et un pas de 24 mm. Les canaux libres mesurent 20 mm.
Les six modules RF sont disposés en deux colonnes. Au-dessus, la carte de commande
mesure 240 × 6 × 72 mm. Chaque volume électronique possède son propre maillage.
Les ailettes partagent leurs nœuds de pied avec la semelle.

| Groupe | Hex8 | λ (W/m/K) | ρ (kg/m³) | Cp (J/kg/K) |
|---|---:|---:|---:|---:|
| Semelle | 13 500 | 180 | 2 700 | 900 |
| Ailettes | 3 000 | 180 | 2 700 | 900 |
| Amplificateurs | 3 456 | 42 | 3 100 | 780 |
| Commande | 360 | 5 | 1 900 | 1 000 |

Total de **20 316 Hex8 et 30 639 nœuds**. Les propriétés équivalentes sont
constantes et isotropes. Les jeux sont des interfaces sans capacité thermique.
Chaque empreinte côté semelle et sa face en vis-à-vis couvrent exactement la même
surface, avec des discrétisations différentes.

| Couplage | Épaisseur | Modèle | Saut moyen calculé à midi |
|---|---:|---|---:|
| RF-01 et RF-02 | 0,2 mm | Pâte, λ = 2 W/m/K | 0,521 K |
| RF-03 et RF-04 | 1 mm | Pad, λ = 3 W/m/K | 1,736 K |
| RF-05 et RF-06 | 0,5 mm | Contact équivalent, h = 900 W/m²/K | 5,787 K |
| Commande | 1 mm | Air immobile, λ = 0,028 W/m/K, et rayonnement gris | 18,985 K |

Les couches conductrices utilisent l’épaisseur géométrique. Le contact direct
des deux derniers modules RF intègre déjà la résistance d’assemblage.
Dans le jeu sous la carte, le facteur de vue est assimilé à 1 entre plans
proches, avec ε = 0,85 et 0,80. Le calcul à midi répartit les 12 W en
9,185 W conduits et 2,815 W rayonnés.

## Chargements et limites

- **Électronique**. Chaque RF de 96 × 9 × 120 mm génère uniformément 60 W.
  La face arrière de la carte reçoit 12 W par flux surfacique. Les autres faces
  côté électronique sont adiabatiques, sauf les interfaces et les rails du banc.
- **Soleil**. Le flux arrive suivant −Y, perpendiculairement à la semelle.
  Le groupe **Projection-soleil** comprend les nez, les fonds de canaux et les marges
  exposées. Les flancs parallèles au faisceau sont exclus. L’aire éclairée de
  0,216 m² absorbe 0,65 × 850 × 0,216 = **119,34 W** à midi.
  L’orientation est fixe, sans calcul de trajectoire solaire.
- **Convection**. L’air est à 35 °C. En stationnaire, les canaux utilisent
  h = 1,55 |ΔT / 1 K|^0,25 en W/m²/K. Les chants utilisent h = 6 W/m²/K.
  Le nez des ailettes et les marges suivent une table de température de film.
  Les coefficients sont des hypothèses à remplacer par des données de mesure
  ou une corrélation validée pour le montage réel. Le modèle ne résout pas
  l’écoulement ni le réchauffement progressif de l’air entre les ailettes.
- **Rayonnement**. Chaque canal forme une enceinte diffuse grise à ε = 0,85.
  Les ouvertures en bas, en haut et vers l’arrière voient un environnement
  noir à 35 °C. Ces ouvertures laissent sortir le rayonnement. Un miroir
  spéculaire y renverrait artificiellement de l’énergie. Les faces dégagées
  rayonnent directement vers l’ambiance. Aucune paroi de canal ne reçoit
  les deux modèles d’échange infrarouge.
- **Cycle**. La journée commence à 35 °C sur tous les solides, à puissance
  électronique constante. Le soleil est nul avant 6 h et après 18 h, avec
  600 W/m² à 9 h et 15 h et 850 W/m² à 12 h. Les valeurs sont interpolées
  linéairement. Une table h(T_surface, t) remplace la corrélation stationnaire
  dans les canaux et augmente h de 35 % au milieu du jour. Le pas d’une heure
  et Euler implicite servent à suivre la tendance journalière. L’état
  initial est un démarrage à froid, sans mise en régime cyclique préalable.

## Résultats de contrôle

| Calcul | Minimum global | Maximum semelle | Maximum RF | Maximum carte |
|---|---:|---:|---:|---:|
| Midi | 91,26 °C | 103,80 °C | 107,01 °C | 115,35 °C |
| Nuit | 78,89 °C | 90,85 °C | 93,86 °C | 102,69 °C |
| Banc | 45,00 °C | 57,17 °C | 62,04 °C | 75,07 °C |
| Midi, variante pad | 91,26 °C | 103,79 °C | 107,01 °C | 97,31 °C |

À midi, les 491,34 W entrants sont compensés par 324,62 W de convection,
64,53 W de rayonnement extérieur direct et 102,19 W par les ouvertures.
Les transferts entre modules et semelle sont internes. Les compter une seconde
fois fausserait le bilan. L’écart absolu calculé est inférieur à 0,000001 W
dans les trois calculs stationnaires. Sur le banc, les rails évacuent 388,17 W.

Le contrôle indépendant des contacts donne ΔT = P/(h A) pour chaque empreinte RF
de 0,01152 m². Les sauts du tableau sont les différences entre les températures
moyennes des faces opposées, pondérées par leur aire. Chaque module transfère 60 W.
Pour tester une correction, remplacer le jeu d’air par un pad de même épaisseur
et de conductivité 3 W/m/K. Supprimer également **IR-jeu** car le pad remplit
l’espace. Le saut moyen passe de 18,985 à 0,231 K et le point le plus chaud
se déplace vers **RF-06**. Le calcul néglige les résistances de contact des deux
faces du pad.

Le calcul **Cycle-24h** enregistre 25 instants, dont l’état initial. La carte
atteint 106,23 °C à 12 h, un maximum échantillonné de **107,57 °C à 15 h** et
102,27 °C à 24 h. Le contour thermique du fichier s’ouvre sur le dernier état
de cette étape quand elle est sélectionnée. Utiliser une courbe XY de température
au nœud 30014 pour suivre la carte. Les lois de convection du cycle et de
**Midi** diffèrent, et le cycle tient compte de l’inertie thermique.

### Variante avec une seule enceinte côté ailettes

Dans le cas initial, chaque ailette opaque court sur toute la hauteur et sépare
deux canaux voisins. Les parois des canaux ne se voient donc pas directement
d’un canal à l’autre. Cette décomposition simplifie les ouvertures et donne un
bilan par canal. Elle traite cependant les deux flancs extérieurs et les bandes
de semelle adjacentes comme entièrement dégagés. En réalité, ils se voient.

La variante **IR-Dissipateur** utilise un seul groupe **Peau-dissipateur**.
Il contient les 30 flancs, les 15 nez et toute la semelle visible côté ailettes,
y compris les deux marges de 8 et 12 mm. L’ensemble couvre 10 500 faces,
soit 1,080 m². Les chants en haut et en bas et les côtés de la semelle restent
dans **IR-chants** sur **Tranches**. Le rayonnement du jeu sous la carte reste
indépendant. Aucune face de la peau ne rayonne une seconde fois vers l’ambiance.

L’enceinte s’étend 12 mm au-delà des nez. Les ouvertures noires à 35 °C
occupent les cinq côtés libres. Leurs 392 polygones de fermeture sont créés
par le script. Les 352 nœuds auxiliaires portent uniquement la géométrie
des ouvertures. Le calcul conserve 30 639 inconnues thermiques. Les groupes
de convection et la projection solaire restent identiques au cas initial.

| Grandeur | 14 canaux et marges dégagées | Enceinte unique |
|---|---:|---:|
| Maximum stationnaire à midi | 115,35 °C | 115,82 °C |
| Maximum stationnaire de nuit | 102,69 °C | 103,08 °C |
| Maximum sur banc | 75,07 °C | 75,07 °C |
| Rayonnement net vers l’extérieur à midi, chants compris | 166,72 W | 163,65 W |

Un calcul de contrôle avec les 14 canaux et deux enceintes supplémentaires
pour les marges donne 115,80 °C à midi. À 0,02 °C près, il retrouve le résultat
de l’enceinte commune. L’écart avec le cas initial vient donc surtout des marges.
Le découpage des ouvertures compte aussi. À 2 048 rayons par facette, passer
de 1 à 10 bandes sur la hauteur des ouvertures latérales et frontale réduit
le défaut maximal brut des facteurs de vue de 55,2 % à 11,1 % et fait passer
le maximum de 115,84 à 115,82 °C. Cet indicateur mesure le défaut de fermeture
des sommes de facteurs de vue avant équilibrage. Il ne chiffre pas l’erreur
sur la température.

### Sensibilité numérique

- Les 14 enceintes utilisent 2 048 rayons par facette. Le défaut maximal brut
  des sommes des facteurs de vue avant équilibrage est de 11,7 %. En passant
  de 256 à 2 048 rayons sur ce même maillage, la température maximale à midi
  varie de 0,049 °C et la puissance totale par les ouvertures de 0,38 W.
  L’équilibrage impose la conservation mais ne garantit pas la précision
  du flux sur chaque facette.
- À 256 rayons, doubler la discrétisation sur la profondeur des ailettes
  (8 éléments au lieu de 4, 23 316 Hex8 au total) déplace le maximum
  stationnaire de 0,029 °C. Le budget des liens radiatifs limite le
  raffinement simultané du maillage et des rayons.
- Sur un modèle réduit à 6 936 Hex8 et 256 rayons, diviser le pas par deux
  (60 puis 30 min) fait passer le pic de 107,60 à 107,34 °C. Les deux pics
  tombent à 15 h. Raffiner davantage pour étudier un démarrage rapide.
- Ces contrôles évaluent la cohérence du modèle. La prédiction d’une antenne
  réelle demanderait ses pertes, ses matériaux, l’état de ses interfaces,
  le vent et des mesures.

## Test automatisé `test-dissipateur`

Le test rapide ouvre le modèle sans résultats, vérifie le maillage, la taille du
groupe **Flancs-et-fonds** et les diagnostics de **model.check**. Il fait partie
de la suite ordinaire du moteur.

```sh
cargo test -p fieldcraft-engine --test test-dissipateur
```

Pour inclure le test lourd, lancer depuis la racine du dépôt

```sh
cargo test -p fieldcraft-engine --test test-dissipateur -- --include-ignored
```

Ce test résout **Midi** sur le modèle à 14 canaux, puis les quatre étapes sur
la variante à enceinte unique. Il vérifie la puissance solaire absorbée, le
transfert aux sept interfaces, le bilan de puissance à midi, les températures
maximales de référence et les 25 instants du cycle. Il s’exécute aussi dans
la suite lourde mensuelle. Il travaille en mémoire et conserve les fichiers
de résultats existants. Prévoir plusieurs minutes pour le calcul complet.

## Reproduire les essais

Depuis la racine du dépôt, ces commandes utilisent le fichier fourni et
écrivent leurs résultats dans `target/`. Créer ce répertoire si Cargo est
configuré pour compiler ailleurs.

```sh
cargo run --locked -p fieldcraft-cli -- run examples/test-dissipateur/calcul.json
cargo run --locked -p fieldcraft-cli -- run examples/test-dissipateur/variante-pad.json
cargo run --locked -p fieldcraft-cli -- run examples/test-dissipateur/variante-enceinte.json
```

Ouvrir ensuite `target/test-dissipateur-resultats.fc`, `target/test-dissipateur-pad.fc` ou
`target/test-dissipateur-enceinte-unique.fc`. Le premier et le troisième contiennent
les quatre étapes. La variante avec pad contient uniquement **Midi**.
Pour comparer les deux traitements radiatifs, sélectionner les vues **Midi-Electronique**, **Midi-Ailettes**,
**Nuit-Electronique**, **Banc-Electronique** ou **Cycle-24h-Electronique**.
Les variantes côté ailettes sont également disponibles.

[recipe.json](recipe.json) reconstruit le fichier source sans résultats avec
les commandes FieldCraft. La dernière commande écrit dans
`examples/test-dissipateur/test-dissipateur.fc`. Enregistrer les modifications personnelles
sous un autre nom avant de le régénérer. Les empreintes et les plans de fermeture
utilisent les identifiants de faces et de nœuds de ce maillage. Après un changement
des divisions, vérifier et reconstruire ces groupes et les trois ouvertures de
chaque canal avant le calcul.

## Repères bibliographiques

La géométrie est originale. Le choix du refroidissement passif et des modules
répartis s’inspire des travaux de [Nguyen et al. sur les dissipateurs d’antennes
actives 5G](https://journals.itb.ac.id/index.php/jets/article/view/16784).
Leur étude porte sur des ailettes en V. Ici, les ailettes droites facilitent la
vérification des aires et des échanges. La conductivité de 3 W/m/K correspond
à un ordre de grandeur documenté dans la [fiche Henkel du BERGQUIST GAP PAD
TGP 3000](https://datasheets.tdx.henkel.com/BERGQUIST-GAP-PAD-TGP-3000-en_GL.pdf).
