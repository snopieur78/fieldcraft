# Une plaque exposée au soleil

Depuis la racine du dépôt, ouvrir le modèle sans résultats puis lancer **Solve → Heat Transfer**.

```sh
cargo run -p fieldcraft -- examples/thermal-solar/soleil.fc
```

Les deux étapes partent de la même plaque à 20 °C à 00 h. **Midi** s'arrête à 12 h
et **Minuit** à 24 h. Les calculs sont indépendants. Les incréments durent 15 min.

| Résultat à la fin de chaque étape | Midi | Minuit |
|---|---:|---:|
| Puissance solaire absorbée | 640 W | 0 W |
| Puissance de convection vers la plaque | −302,48 W | −208,61 W |
| Température de la face supérieure, nœud 101 | 75,43 °C | 61,18 °C |
| Température de la face inférieure, nœud 1 | 66,77 °C | 66,52 °C |

Dans **Loads & BCs**, modifier **Soleil** pour changer l'absorptivité (0,8),
le flux incident (800 W/m²) ou le cycle de 24 h. La face **Dessus** mesure 1 m².
Elle reçoit 640 W de 6 h à 18 h, soit 7,68 kWh sur la journée. Le flux saisi
est celui qui atteint cette face. Les autres faces sont isolées.

Modifier **Air** pour comparer McAdams (α = 2 à 1 K, n = 0,25) à un coefficient
constant ou à une table. Pour un premier essai, saisir les couples (20 °C, 5)
et (80 °C, 10) dans **Table h(T)**, avec h en W/(m² K). Comparer la température
de surface et la moyenne surface-air dans **Evaluate at**. Relancer le calcul
après chaque changement.

Les propriétés du solide et les coefficients sont des valeurs d'exercice.
La recette construit la plaque et résout les deux étapes en ligne de commande.

```sh
cargo run -p fieldcraft-cli -- run examples/thermal-solar/recipe.json
```

Pour recréer le fichier sans résultats, remplacer les deux commandes `solve.heat`
à la fin de la recette par cette commande et exécuter la recette modifiée.

```json
{"command":"file.save_as","params":{"path":"examples/thermal-solar/soleil.fc","results":false}}
```
