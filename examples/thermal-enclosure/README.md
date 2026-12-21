# Enceinte radiative cubique

Six blocs Hex8 indépendants entourent une cavité de 1 m de côté. Leurs faces
intérieures coïncident le long des arêtes. Les blocs ne partagent aucun nœud
et ne conduisent donc pas la chaleur entre eux.

## Lancer le calcul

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

Dans **Interactions → Thermal Couplings → Radiative Enclosure**, ajouter une ligne
par groupe avec **+ Add**. Chaque ligne associe un groupe de faces à son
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
  les maillages non conformes sur ces arêtes, les ouvertures, les intersections
  de solides et le cumul d’un autre rayonnement sur la même face.
- La commande `interaction.enclosure.factors` donne les facteurs directs par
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
