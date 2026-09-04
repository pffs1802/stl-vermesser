# stl-vermesser

Misst eine bestehende STL vollstaendig aus, damit sie exakt in CAD nachgebaut werden kann —
und prueft danach nach, ob der Nachbau wirklich passt.

## Benutzen

    python vermesser.py mess teil.stl
    python vermesser.py diff teil.stl nachbau.stl

Oder: **STL auf `vermessen.bat` ziehen.** Das misst, rendert das Geruest zur STL und prueft
sie sofort gegen das Original - am Ende steht die Abweichung in mm. Ohne Zutun.
(`--kein-nachbau` schaltet das Rendern ab, `--keine-skizze` das PNG.)

## Was rauskommt (neben der STL)

| Datei | Inhalt |
|---|---|
| `<name>_MESSBERICHT.md` | alles zum Lesen: Masse, Dicken, Bohrungen, Kanten, Radien, Symmetrie |
| `<name>_MASSE.json` | dieselben Zahlen maschinenlesbar (fuer Generatoren/Skripte) |
| `<name>_GERUEST.scad` | OpenSCAD-Startpunkt: Stapel echter Querschnitte entlang der besten Achse (Stufen inklusive) |
| `<name>_SKIZZE.png` | bemasste Draufsicht + Seitenansicht mit Z-Ebenen |
| `<name>_NACHBAU.stl` | das gerenderte Geruest, direkt gegen das Original geprueft |

## Was erkannt wird

- Aussenmasse, Volumen, Oberflaeche, Schwerpunkt, Wasserdichtigkeit
- **Ebenen** mit exaktem Umriss, zerlegt in gerade Kanten und Kreisboegen (R + Winkel)
- **Dicken** aus parallelen Flaechenpaaren, **Z-Stufen**
- **Bohrungen / Zapfen / Radien**: Durchmesser, Achse, Mittelpunkt, Tiefe, innen/aussen,
  Bogenabdeckung und Rundheit (Abweichung vom idealen Kreis)
- **Wandstaerke** per Messstrahlen (haeufigster Wert, Median, duennste Stelle)
- **Symmetrie** zu den drei Hauptebenen
- ehrliche Angabe, wieviel Prozent der Oberflaeche *nicht* als Ebene/Zylinder erklaerbar sind
  (Freiform, Kugel, Kegel) — dieser Teil muss von Hand nachgebaut werden

## Der eigentliche Trick: `diff`

Nachbau als STL exportieren und gegen das Original halten:

    python vermesser.py diff original.stl nachbau.stl

Misst beidseitig 2x40.000 Punkte und sagt, wie weit die Teile auseinander liegen —
inklusive Koordinaten der schlimmsten Stellen. Unter 0,02 mm = identisch.
So lange nachbessern, bis das Urteil PERFEKT lautet.

## Grenzen

- Kugeln, Kegel und Freiformflaechen werden nicht als Feature erkannt, nur als Restanteil gemeldet
- das SCAD-Geruest baut das Teil aus Querschnitten Schicht fuer Schicht auf. Alles, was in
  Aufbaurichtung prismatisch ist, sitzt damit exakt; **quer liegende Rundungen stecken als
  Treppe drin** - sie stehen unten als fertige, auskommentierte cylinder()-Zeile bereit
- Gewinde werden als Restflaeche gezaehlt, nicht vermessen

Getestet 30.08.2026: Prueftteil mit bekannten Massen (60 x 34 x 7,5, R6-Ecken, 2x Ø5,2,
Ø3 Durchgang, Ø8 Zapfen) — alle Werte auf 0,00 mm getroffen, Geruest-Nachbau 0,005 mm Abweichung.
