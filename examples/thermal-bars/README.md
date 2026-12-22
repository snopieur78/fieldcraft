# Two bars with independent meshes

From the repository root, open the ready-to-solve model with
`cargo run -p fieldcraft -- examples/thermal-bars/deux-barres.fc`.
The accompanying `recipe.json` builds and solves it with
`cargo run -p fieldcraft-cli -- run examples/thermal-bars/recipe.json`.
The saved model omits results so that it opens for editing.

Two 100 × 20 × 20 mm bars have conductivity 20 W/(m K). The 5 mm gap has no
elements. The two meshes share no nodes. The only link is `Jonction`, a direct
conductance of 100 W/(m² K) between 4 Hex8 faces on A and 16 on B. The ends
are held at 100 °C and 20 °C. All other exposed faces are insulated.

## Check the full interface

Solve the steady step `Thermique`. Each bar has resistance L/(kA) = 12.5 K/W
and the interface has resistance 1/(hA) = 25 K/W. Adding the three resistances
in series gives 80 K / 50 K/W = **1.6 W** from A to B. The interface temperatures
are **80 °C** at node 11 and **40 °C** at node 100.

## Inspect the bars separately

After solving, open **Results → Region**. Check **Barre-A** and set **Range**
to **Visible**. With both legend limits on Auto, the temperature spans
80–100 °C. Select **Barre-B** alone to see 20–40 °C. Switch to **Global**
to compare the bars on the same 20–100 °C colour scale.

Check both groups to see their union, or use **Show all** to remove the
filter. The filter only changes the results display. The step heat balance,
the 1.6 W transfer and the model's groups stay unchanged. The interface
groups contain faces only and do not appear in the element list.

## Try a smaller coupling

In **Groups (Sets)**, edit each interface with **El. faces → Ids**. Keep just
one quarter of the area on each side.

| Group | Face IDs to keep |
|---|---|
| Interface-A | `10:4` |
| Interface-B | `41:6, 51:6, 81:6, 91:6` |

Apply both changes before solving again. The same coupling now covers 100 mm².
The temperature field spreads laterally near the joint. Reopen the original
without saving to restore the full area.
