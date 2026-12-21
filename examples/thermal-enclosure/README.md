# Enceintes radiatives

## Virole ouverte avec un plan de symétrie

```sh
cargo run -p fieldcraft -- examples/thermal-enclosure/virole.fc
```

La virole a un rayon intérieur de 1 m et une hauteur de 1 m. Les 32 faces
internes du groupe `Interieur` sont noires et maintenues à 126,85 °C.
La coupe à mi-hauteur du tube complet est un miroir idéal. L’extrémité
haute voit un environnement noir uniforme à 26,85 °C. La recette
`virole.json` reconstruit le modèle puis demande les facteurs et la résolution.

1. Dans **Interactions**, éditer **Cavite**. Vérifier les normales vers
   l’axe et les deux contours dans la vue 3D. Sur une cavité ouverte,
   créer le groupe par **Element faces** sur la peau intérieure. L’extraction
   depuis les volumes suppose que la cavité est séparée de l’extérieur.
2. Dans **Virtual boundaries**, le contour 1, en bas, est un **Specular
   mirror**. Il réfléchit les rayons sans absorber ni émettre de chaleur.
   Le contour 2, en haut, est une **Opening to ambient**. Une ouverture
   physique vers l’extérieur doit conserver cet échange. Pour représenter
   un tube de 1 m ouvert aux deux bouts, choisir ce type aux deux extrémités.
3. Avec le modèle initial, lancer **Solve → Heat Transfer**. Pour 4 096
   rayons par facette, la paroi perd environ **2 568,31 W**. La ligne
   `Cavite · openings` vaut −2 568,31 W dans les apports au solide et la
   réaction de température vaut +2 568,31 W. La puissance de la paroi et
   celle de l’ouverture décrivent le même transfert. Doubler la perte
   pour obtenir celle du tube symétrique complet de 2 m.

Le miroir ramène certains rayons à leur ouverture de départ. Le facteur
de retour vaut environ 0,17083 sur ce maillage. En dépliant la symétrie,
on obtient le facteur entre deux disques coaxiaux identiques séparés de
2 m, soit 0,17157 pour des cercles parfaits
([Howell, C-40](https://www.thermalradiation.net/sectionc/C-40.html)).
Le contour polygonal et l’échantillonnage expliquent une différence
possible avec la limite analytique.

### Demi-virole coupée dans la longueur

```sh
cargo run -p fieldcraft -- examples/thermal-enclosure/demi-virole.fc
```

Cette variante représente un tube de **1 m ouvert aux deux bouts**. Les
deux demi-disques sont définis par les nœuds 1, 33, 65 et 3, 35, 67.
Le miroir occupe le plan longitudinal. À 4 096 rayons par facette,
on trouve **1 918,10 W** sur la moitié modélisée. Pour vérifier la
symétrie, ouvrir `virole.fc` et remplacer les deux règles par une seule
**Opening to ambient** à 26,85 °C sans numéro de contour. On obtient
**3 839,47 W** pour ce tube complet. Le double du résultat de la
demi-virole s’en écarte de moins de 0,1 %.

### Définir les fermetures virtuelles

Dans **Radiative Enclosure → Virtual boundaries**, utiliser **+ Add**
pour chaque règle. Les fermetures n’ajoutent aucun degré de liberté
thermique. Un contour libre sans règle empêche le calcul.

- **Rim number** désigne un contour plan simple. Les numéros commencent à
  1, par centre des sommets croissant en Z, puis Y, puis X. Vérifier les
  repères après toute modification du groupe. Laisser le numéro vide pour
  appliquer une règle à tous les contours restants.
- **Virtual face group** utilise un groupe existant de faces orientées
  vers la cavité comme frontière optique. Ne pas les inclure dans les
  parois diffusantes de la même enceinte.
- **Boundary nodes** permet de saisir dans l’ordre les nœuds du polygone
  plan sans répéter le premier. Cocher **Use three nodes as a plane** pour
  sélectionner avec trois nœuds non alignés un contour ou une seule chaîne
  d’arêtes libres. Une chaîne se ferme par un segment droit. Pour une
  demi-virole coupée dans la longueur, définir ainsi les deux demi-disques
  puis fermer le rectangle restant avec un miroir.
- Les groupes et les polygones explicites sont traités avant la numérotation
  automatique. Utiliser des contours sans croisement, trou ni recouvrement.
  Un contour gauche doit être découpé en plusieurs polygones plans.
- Pour une ouverture, renseigner **Radiation temperature** ou, en régime
  transitoire, **Temperature history** avec au moins deux instants croissants.
  L’interpolation de température est linéaire et les valeurs aux extrémités
  sont conservées hors de la table. Le modèle d’ouverture suit le
  [manuel thermique ECSS, partie 2A](https://ecss.nl/wp-content/uploads/handbooks/ecss-e-hb/ECSS-E-HB-31-01_Part2A.pdf).

## Cube fermé

Six blocs Hex8 indépendants entourent une cavité de 1 m de côté. Leurs faces
intérieures coïncident le long des arêtes. Les blocs ne partagent aucun nœud
et ne conduisent donc pas la chaleur entre eux.

## Définir une enceinte à partir d’un groupe de surfaces

```sh
cargo run -p fieldcraft -- examples/thermal-enclosure/cube-groupe.fc
```

Le groupe `Cavite-interieure` contient les six faces qui bordent le vide.
Les six groupes individuels servent encore à imposer les températures.
Pour refaire la manipulation, supprimer uniquement l’interaction `Cavite`.

1. Pour créer ton propre groupe, choisir **Element faces**, sélectionner les
   faces côté vide, puis enregistrer la sélection avec **New Element Group**.
   Inclure les deux côtés exposés des ailettes et leur sommet. Chaque face 2D
   utilise les nœuds de son solide. Les coques autonomes ne sont pas prises
   en charge par le solveur thermique.
2. Sélectionner le groupe dans **Groups (Sets)**. Dans **Interactions →
   Thermal Couplings → Check Enclosure Normals**, vérifier que les flèches
   vont de la matière vers le vide. Sur les parois, elles entrent dans la
   boîte. Sur un dissipateur, elles sortent des ailettes. Si une flèche
   rouge signale une fuite ou un revers, contrôler les faces sélectionnées
   et les ouvertures. Le sens découle du solide qui porte la face.
3. Dans **Radiative Enclosure**, choisir **Single group**, sélectionner
   `Cavite-interieure` et entrer une émissivité de 1. Le contrôle des
   normales est aussi disponible directement dans ce formulaire. La
   fermeture et les sondes de visibilité sont vérifiées avant validation.
   Le calcul effectue ensuite le lancer complet des rayons.
4. Lancer **Solve → Heat Transfer**. Avec six faces noires, une à 400 K
   et cinq à 300 K, la puissance **Between faces in group** doit valoir
   **992,3155 W**, soit σ A (400⁴ − 300⁴). C’est la somme des pertes nettes
   des faces qui cèdent de la chaleur. Le bilan signé du groupe est nul.

### Extraire un groupe de faces sur une géométrie complexe

Rassembler les éléments des parois et du dissipateur dans un même groupe
de volumes. Dans **Interactions → Thermal Couplings → Create Enclosure
Surface Group**, choisir ce groupe comme source. Pour le cube, utiliser
`Solides` et donner un nouveau nom au groupe de sortie. Vérifier les six
flèches puis valider. Le groupe créé contient uniquement les faces
détectées. Il est modifiable dans **Groups (Sets)**. Contrôler à nouveau
la sélection après un remaillage.

Les interfaces internes entre éléments voisins sont écartées. La détection
de la peau extérieure utilise des rayons et la connexité des faces.
Vérifier le résultat en présence de plusieurs cavités ou de contacts
complexes. Sur un grand maillage, les flèches sont échantillonnées à
l’écran et chaque face est contrôlée. Les faces choisies explicitement
restent prioritaires si **Include parent elements** est coché.

La recette `recipe-groupe.json` part de `cube.fc` et enregistre la variante
à groupe unique dans `cube-groupe.fc`.

## Lancer le calcul avec plusieurs émissivités

Depuis la racine du dépôt, ouvrir le modèle sans résultats puis lancer
**Solve → Heat Transfer** et consulter les puissances dans **Results**.

```sh
cargo run -p fieldcraft -- examples/thermal-enclosure/cube.fc
```

En ligne de commande, exécuter la recette pour construire le modèle,
extraire les facteurs de forme et résoudre le cas stationnaire.

```sh
cargo run -p fieldcraft-cli -- run examples/thermal-enclosure/recipe.json --results
```

Dans **Interactions → Thermal Couplings → Radiative Enclosure**, choisir
**Multiple groups** et ajouter une ligne par groupe avec **+ Add**. Chaque ligne associe un groupe de faces à son
émissivité. Toutes les faces du groupe partagent cette émissivité et chacune
conserve sa propre radiosité. La sélection de l’enceinte dans l’arbre surligne
les groupes concernés. L’enceinte intervient dans chaque étape thermique.

Pour régénérer le fichier sans résultats, remplacer les deux dernières
commandes de la recette par la commande suivante.

```json
{"command":"file.save_as","params":{"path":"examples/thermal-enclosure/cube.fc","results":false}}
```

## Vérifier le résultat

La paroi gauche est grise, d’émissivité 0,8, à 126,85 °C (400 K). Les cinq
autres parois sont noires à 26,85 °C (300 K). Les températures sont imposées
sur les faces intérieures. Dans ce cas, le contrôle pertinent est la puissance
par paroi. La température des faces imposées reste la même quand on change
l’émissivité.

La paroi gauche voit uniquement des surfaces noires à 300 K. Sa puissance
nette sortante vaut donc ε σ A (400⁴ − 300⁴).

| Contrôle | Référence |
|---|---:|
| Puissance quittant la gauche | +793,8524 W |
| Somme des cinq autres puissances | −793,8524 W |
| Somme sur les six parois | 0 W |
| Puissance à gauche si son émissivité passe à 0,4 | +396,9262 W |
| Puissance de chaque paroi si toutes sont à 300 K | 0 W |

Une valeur positive correspond à une perte du solide vers la cavité. Les
échanges sont internes, donc exclus du total des apports externes. En régime
transitoire les puissances des parois correspondent à la dernière image et
le bilan de stockage porte sur le dernier incrément.

Pour observer une température calculée, désactiver la condition `T-Gauche`
et laisser les cinq autres parois à 26,85 °C. La paroi libre doit atteindre
26,85 °C à l’équilibre. Chauffer ensuite uniquement la paroi droite à 126,85 °C.
La température absolue de la gauche vérifie alors
T⁴ = F × 400⁴ + (1 − F) × 300⁴ avec F ≈ 0,199825.

## Résolution et limites

- Le calcul suppose des surfaces fixes, opaques, grises et diffuses, séparées
  par un milieu transparent. Utiliser des triangles ou quadrilatères plans
  convexes de solides linéaires. Les normales sortantes des solides doivent
  pointer vers le vide. Sélectionner également les surfaces des obstacles.
- Les sommets de chaque arête commune doivent coïncider exactement. Éviter
  les maillages non conformes sur ces arêtes, les ouvertures non déclarées, les intersections
  de solides et le cumul d’un autre rayonnement sur la même face.
- La commande `interaction.enclosure.factors` donne les facteurs incluant les rebonds spéculaires par
  groupe, émetteurs en ligne et récepteurs en colonne. La diagonale peut être
  positive lorsqu’un groupe contient plusieurs faces qui se voient.
- Le lancer de rayons de Sobol calcule la visibilité une fois par résolution.
  La méthode équilibre les aires d’échange pour respecter la réciprocité et
  la fermeture. `raw_error` mesure le défaut maximal de somme de ligne après
  symétrisation, avant équilibrage. Un petit défaut ne garantit pas la précision
  d’un facteur individuel. Comparer les puissances en augmentant les rayons
  par face, puis en raffinant le maillage, particulièrement pour les petits
  obstacles et les faibles écartements.
- Le budget accepté va de 256 à 65 536 rayons par face par puissances de deux.
  Le pas de calcul est plafonné à 67 108 864 rayons et 1 048 576 paires de
  faces visibles, sous réserve des limites du solveur. Un dépassement
  interrompt le calcul avec un diagnostic.

Les équations de radiosité suivent [Lienhard et Lienhard, §10.4](https://wiki.epfl.ch/me341-hmt/documents/Lienhard-Lienhard_2008_A%20heat%20transfer%20textbook%20ed3.pdf#page=572).
Le contrôle du cube utilise la [figure 7 de Sönmez et coll.](https://pure.tudelft.nl/ws/portalfiles/portal/69004294/18042019_Manuscript_Sonmez_with_affiliation.pdf#page=5).
