# 3DNA — Refermer un plasmide avec un algorithme génétique

[![tests](https://github.com/Lucasbk38/3DNA/actions/workflows/tests.yml/badge.svg)](https://github.com/Lucasbk38/3DNA/actions/workflows/tests.yml)
![Python 3.11+](https://img.shields.io/badge/python-3.11%2B-blue)

> Projet d'équipe d'une semaine (CentraleSupélec, *Théorie des jeux et algorithmes évolutionnaires*, 4 étudiants),
> repris par la suite. 🇬🇧 English version: [README.md](README.md)

Une séquence d'ADN peut être transformée en courbe 3D : chaque paire de nucléotides consécutifs
(un *dinucléotide*, par ex. `AG`) courbe et tord la double hélice selon un jeu d'angles
caractéristique. Appliquée à un **plasmide**, une molécule d'ADN circulaire dans la réalité, la
table d'angles standard produit une courbe ouverte dont les deux extrémités sont éloignées.

Nous avons écrit un **algorithme génétique qui fait évoluer la table d'angles** jusqu'à ce que la
trajectoire du plasmide se referme sur elle-même, en restant dans l'incertitude expérimentale de
chaque angle. L'idée était d'utiliser les plasmides, dont on connaît la forme (une boucle), pour
ajuster le modèle. L'ironie ne nous a pas échappé : nous avons utilisé des algorithmes *génétiques*
pour travailler sur du matériel *génétique*.

<p align="center">
  <img src="documents/plasmid-before-after.png" alt="Trajectoire 3D du plasmide 8k avec la table d'angles standard et la table évoluée" width="95%"/>
</p>

**Points clés**

- Referme un plasmide de 7 939 pb à **0,19 Å** (environ 1/18 de l'espacement de 3,38 Å entre paires
  de bases) en ~45 s sur un ordinateur portable, et un plasmide de 180 184 pb à 2,6 Å.
- **Évaluation de la fitness 40 fois plus rapide** après réécriture du calcul de trajectoire sous
  forme d'un arbre dédupliqué et vectorisé (NumPy) de produits matriciels.
- Conception modulaire : chaque étape de l'algorithme génétique est une classe abstraite avec des
  implémentations interchangeables, et toute combinaison se compare en un seul appel.
- 43 tests unitaires (pytest). Huit bugs trouvés en reprenant le code, chacun corrigé avec un test
  de non-régression.
- Stack : Python 3.11, NumPy, Matplotlib, pytest.

## Résultats

Les distances ci-dessous sont la fitness : la moyenne de l'écart entre les copies des deux premiers
nucléotides et les vrais, en Å (1 Å = 0,1 nm ; deux paires de bases consécutives sont espacées de 3,38 Å).

| Séquence | Longueur | Tables aléatoires (gén. 0) | Après 1024 générations | Temps d'exécution |
| --- | --- | --- | --- | --- |
| `plasmid_8k.fasta` | 7 939 pb | ~400–1 500 Å | **0,19 Å** (graines 1/2/3 : 0,19 / 0,81 / 2,3 Å) | ~45 s |
| `plasmid_180k.fasta` | 180 184 pb | ~3 000 Å | **2,6 Å** | ~6 min |

Le plasmide se referme à une fraction de l'espacement entre paires de bases, en moins d'une minute
sur un ordinateur portable. Ne refermer que la position (`FitnessNorm2Last`, sans tenir compte de
la direction) est bien plus facile : on atteint 0,005–0,1 Å sur le plasmide 8k (graines 1/2/3 :
0,10 / 0,057 / 0,005 Å). Les meilleures tables sont sauvegardées dans
[`gen/rotTableExamples/`](gen/rotTableExamples), avec le score dans le nom de fichier, et
`python -m gen` reproduit le résultat 8k (avec graine).

Le framework est conçu pour que toute combinaison sélection / croisement / mutation / fitness
puisse être comparée en un seul appel. Comparaison des stratégies de sélection, tout le reste étant
fixé (plasmide 8k, moyenne de 3 exécutions chacune, axe y : log₁₀ de la distance du meilleur
individu en Å) :

<p align="center">
  <img src="documents/selection-benchmark.png" alt="Comparaison des stratégies de sélection" width="85%"/>
</p>

L'élitisme (garder le meilleur) converge le plus vite au début, puis stagne. Le tournoi avec espoir
(le perdant d'un tournoi gagne quand même avec une probabilité de 1 %) conserve assez de diversité
pour continuer à progresser et finit premier : médiane de 0,78 Å sur les 3 exécutions, contre
1,7–3,1 Å pour les autres. Avec seulement 3 exécutions par stratégie et un grand écart entre les
graines, ce classement est indicatif, pas statistiquement établi.

## Fonctionnement

<p align="center">
  <img src="documents/RotTable.png" alt="Table de rotation" width="45%"/>
  <img src="documents/Traj3D.png" alt="Construction de la trajectoire 3D" width="50%"/>
</p>

**Individu.** Une table de rotation : pour chacun des 10 dinucléotides indépendants (les 6 autres
s'en déduisent par complémentarité), trois angles en degrés : *twist* (rotation autour de l'axe de
l'hélice), *wedge* (angle de courbure) et *direction* (dans quelle direction la courbure a lieu).
Chaque angle est contraint à `moyenne ± écart-type` de la table expérimentale
[`dna/table.json`](dna/table.json), si bien que chaque solution reste physiquement plausible. La
table donne un écart-type nul à toutes les directions, qui restent donc à leur moyenne : seuls les
twists et les wedges évoluent (20 paramètres libres).

**Fitness (maximisée, 0 est parfait).** Nous construisons la trajectoire 3D en enchaînant des
matrices de transformation homogènes 4×4 (`dna/Traj3D.py`) et mesurons à quel point elle échoue à
se refermer. La séquence est prolongée par des copies de ses premiers nucléotides (c'est une boucle).
`FitnessNorm2Last` mesure l'écart entre la copie du premier nucléotide et le vrai.
`FitnessNorm2AvgLast2` fait de même pour les **deux** premiers nucléotides : la courbe doit donc
aussi revenir *dans la bonne direction*, et la boucle se ferme en douceur au lieu de former un coude.

**Boucle de génération** (`gen/genetic.py`) :

```
evaluate → select survivors (keep_rate)
         → mutated copies of survivors (duplicate_rate)
         → fresh random individuals, "salt" against premature convergence (salt_rate)
         → crossover to refill the population → mutate the children
```

**Opérateurs interchangeables.** Chaque étape est une classe de base abstraite (`Selection`,
`Crossover`, `Mutation`, `Fitness`), et `benchmark()` exécute le produit cartésien des listes
qu'on lui fournit :

| Étape | Implémentations |
| --- | --- |
| Sélection | `Elitism`, `Tournament`, `TournamentWithHope`, `Roulette`, `Rank` |
| Croisement | `Mean`, `FitnessWeightedMean`, `ChooseBetweenParents` |
| Mutation | `GaussianAdditive`, `GaussianAdditiveDelta` (à l'échelle de l'écart-type de chaque angle), `GaussianMultiplicative`, `GaussianAdditiveDeltaLog10FitnessAnnealed` (le pas diminue à mesure que la fitness s'améliore) |
| Enveloppes de mutation | `ThresholdMutation` (appliquer avec une probabilité *p*), `SimulatedAnnealingMutation` (décroissance géométrique de n'importe quel paramètre, par ex. σ·αⁿ) |
| Fitness | `FitnessNorm2Last`, `FitnessNorm2AvgLast2` |

Les enveloppes se composent comme des décorateurs, si bien que la meilleure configuration (trouvée
par recherche sur grille sur σ, α, le type de mutation et la taille de population, 3 graines
chacune) s'écrit en un seul appel :

```python
benchmark(
    1024, 64,                 # generations, population size
    1/8, 1/8, 1/64,           # keep_rate, duplicate_rate, salt_rate
    "data/plasmid_8k.fasta",
    [TournamentWithHopeSelection(hopeProbability=.01)],
    [ThresholdMutation(
        SimulatedAnnealingMutation(GaussianAdditiveDeltaMutation(sigma=.3), key="sigma", alpha=.999),
        mutation_probability=.2)],
    [FitnessWeightedMeanCrossover()],
    [FitnessNorm2AvgLast2()],
)
```

## Exécution

Nécessite Python ≥ 3.11.

```bash
python3 -m venv venv && source venv/bin/activate
pip install -r requirements-dev.txt   # requirements.txt + pytest, pytest-cov

python -m gen                          # lance l'AG / le benchmark configuré dans gen/__main__.py
                                       # (meilleure table → gen/rotTableExamples/, courbe de convergence → fig.png)
python -m pytest                       # tests unitaires
```

Lancer les commandes depuis la racine du dépôt (`dna/table.json` est chargé avec un chemin relatif).
Alternatives Docker et conda : [INSTALL.md](INSTALL.md).
`gen/result_on_plasmid.py::any_rottable_result(json, fasta)` recharge une table sauvegardée et trace
la trajectoire 3D obtenue.

## Structure du projet

```
dna/    modèle 3D, fourni par le cours (calcul de trajectoire réécrit par nous) :
        RotTable (table d'angles), Traj3D (trajectoire + tracé)
gen/    notre algorithme génétique : genetic.py (boucle + benchmark), selection.py, crossover.py,
        mutation.py, fitness.py, rotTableExamples/ (meilleures tables trouvées)
tests/  tests unitaires : RotTable, Traj3D (version rapide vs. boucle de référence), fonctions de
        fitness et chaque opérateur de sélection / croisement / mutation
data/   séquences FASTA (plasmides 8k et 180k)
```

## Équipe et mon rôle

Quatre étudiants, une semaine. Chacun a touché à toutes les parties de l'algorithme et les choix de
conception ont été discutés ensemble, mais j'ai (**Lucas Bello-Kern**) tenu le rôle de référent
technique, ayant déjà implémenté des algorithmes génétiques :

- **Architecture et organisation.** J'ai conçu la structure du code : un fichier par étape de
  l'algorithme, chaque étape étant une classe abstraite (`Selection`, `Crossover`, `Mutation`,
  `Fitness`) branchée sur une unique boucle de génération. J'ai ensuite réparti le travail et
  expliqué à chaque coéquipier quoi implémenter et comment. Ainsi, quatre personnes ont pu écrire
  des opérateurs en parallèle sans conflit, et `benchmark()` peut comparer n'importe quelle
  combinaison sans toucher à la boucle.
- **Opérateurs de mutation.** Variantes gaussiennes, pas dépendant de la fitness, et enveloppes
  composables `ThresholdMutation` / `SimulatedAnnealingMutation`.
- **Performance.** J'ai réécrit le calcul de trajectoire (`dna/Traj3D.py`) :
  - la transformation 4×4 de chacun des 16 dinucléotides est construite une seule fois (cinq
    produits matriciels par paire de bases → un seul) ;
  - un générateur ne produit que les points dont la fitness a besoin au lieu de stocker toute la
    trajectoire ;
  - la chaîne de produits est réduite sous forme d'un **arbre équilibré où les sous-produits
    identiques ne sont calculés qu'une fois** (dans l'esprit de la compression par grammaire
    Re-Pair). L'arbre ne dépend que de la séquence : il est construit une fois et réutilisé à chaque
    évaluation, qui ne coûte plus qu'un produit numpy par lots à chaque niveau.

  Une évaluation de la fitness sur le plasmide de 180k pb est passée d'environ 88 ms à environ 2 ms
  (×40).
- **Modélisation.** Fonctions de fitness, et symétrie du complémentaire inverse pour que les 16
  dinucléotides soient décrits par 10 jeux d'angles indépendants.

Coéquipiers (axe principal, chacun a aussi contribué ailleurs) :

- **Farès Gati** : boucle de génération, opérateurs de croisement (`FitnessWeightedMean`,
  `ChooseBetweenParents`), vérification des types.
- **Florian Song** : opérateurs de sélection, tests unitaires de la sélection, du croisement et de
  la mutation.
- **Arthur Hakimi** : benchmarking et réglage de σ, sauvegarde et rechargement des meilleures tables
  (`result_on_plasmid.py`).
- **Arthur et Florian** : rapport écrit et diapositives.

Rapport complet (FR) : [`Rapport_EI_Jeux__evolutionnaires.pdf`](Rapport_EI_Jeux__evolutionnaires.pdf) ·
Diapositives : [`SLIDE.pdf`](SLIDE.pdf)

## Reprise du code après le cours

Le code a été repris quelques mois plus tard :

- **Performance** : l'arbre de produits dédupliqué décrit plus haut (×40 par évaluation sur le
  plasmide 180k), qui a ramené une exécution de 10 minutes à 45 secondes et rendu abordable une
  recherche d'hyperparamètres de 144 exécutions.
- **Bugs trouvés et corrigés**, chacun avec un test de non-régression :
  - la fitness de fermeture comparait la copie du 2e nucléotide au 3e (erreur d'un cran), si bien
    que même une boucle parfaitement fermée obtenait ≈ 1,7 Å ;
  - le recuit simulé était silencieusement ignoré quand il était enveloppé dans
    `ThresholdMutation`, donc σ ne diminuait jamais ; `benchmark()` partageait en plus l'objet de
    mutation entre les exécutions, si bien que le recuit se poursuivait d'une exécution à la
    suivante ;
  - une garde comparait la *valeur* d'un angle au lieu de son *indice* : seuls les angles inférieurs
    à 2° pouvaient muter, donc aucun twist et seulement les plus petits wedges ;
  - la liste des fitness était désalignée par rapport aux individus après la sélection, si bien que
    les poids du croisement utilisaient les scores d'autres individus ;
  - `TournamentWithHope` ne laissait jamais réellement gagner le perdant ; un argument par défaut
    mutable partagé dans `RotTable` ; un générateur jamais consommé, qui laissait les graphiques
    vides.
- Les résultats annoncés à la fin de la semaine du cours (< 10⁻¹¹ Å) venaient d'une fitness moins
  exigeante (position seule) et d'une version antérieure du code ; les chiffres ci-dessus sont
  reproductibles avec le code actuel.

## Ce que je ferais avec une semaine de plus

- **Reproductibilité** : un seul `np.random.Generator` initialisé par une graine, passé à chaque
  opérateur, plus une option CLI `--seed`.
- **Configuration** : une CLI et une dataclass de configuration au lieu de modifier
  `gen/__main__.py`.
- **Vitesse** : mettre en cache la fitness des survivants inchangés, et paralléliser les évaluations
  de la population.
- **Tests** : une exécution de bout en bout de l'AG sur une séquence courte.

<details>
<summary><b>Comment prédit-on réellement la structure de l'ADN ?</b> (contexte : ce que ce modèle simplifié est et n'est pas)</summary>

Ce projet est un **modèle simplifié à visée pédagogique**. Refermer une courbe est une contrainte
géométrique, pas une prédiction de la structure réelle. La table d'angles sous-jacente descend du
*modèle de wedge* des dinucléotides pour la courbure de l'ADN
([Bolshoy et al., PNAS 1991](https://pmc.ncbi.nlm.nih.gov/articles/PMC51221)).

En pratique :

- **Mesure** : cristallographie aux rayons X, RMN et cryo-EM.
- **Simulation fondée sur la physique** : dynamique moléculaire tout-atome (AMBER / CHARMM avec des
  champs de force pour l'ADN comme parmbsc1 ou OL15) et modèles à gros grains comme oxDNA.
- **Prédiction séquence → forme** : [DNAshape](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3692085/)
  et [Deep DNAshape](https://pmc.ncbi.nlm.nih.gov/articles/PMC10858265) prédisent des
  caractéristiques locales (largeur du sillon, roll, …). [3DNA](https://x3dna.org) construit et
  analyse la géométrie à partir de paramètres de pas.
- **Apprentissage profond sur les complexes** : AlphaFold 3 et RoseTTAFold All-Atom savent modéliser
  les acides nucléiques, avec toutefois une précision inférieure à celle obtenue pour les protéines.
- **Échelle du génome** : des cartes de contacts Hi-C combinées à des modèles de polymères
  reconstruisent le repliement des chromosomes.

Les plasmides réels obéissent aussi à la **topologie**. Leur nombre d'enlacement *Lk = Twist + Writhe*
est fixé, si bien que le superenroulement, et pas seulement la fermeture, les façonne. Les
algorithmes évolutionnaires apparaissent dans le domaine, surtout pour la structure secondaire de
l'ARN avec pseudo-nœuds ([exemple](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC5125645/)), mais
comme alternative à la programmation dynamique plutôt que comme outil standard. La structure 3D
compte pour la médecine parce qu'elle gouverne la régulation des gènes et la liaison protéine–ADN.
Par exemple, la perturbation des domaines de la chromatine (TAD) peut provoquer des maladies du
développement.

</details>
