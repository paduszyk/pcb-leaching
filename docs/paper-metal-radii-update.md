# Aktualizacja artykułu: produkcyjne promienie metali (2026-12-07)

Fragmenty zastępujące tekst w `PCB-leaching-artykul.pdf` po przejściu produkcji na poziom
BP_TZVP_MR (promienie metali z literatury, reguła Grabdy i in. 2014). Numeracja sekcji jak
w obecnej wersji PDF. Liczby pochodzą z `runs/production-mr`, `library/compatibility` oraz
`library/analysis/radius_robustness_mr_*` (szczegóły: `docs/metal-radius-extension.md`).

Nowa pozycja literatury (dopisać do listy):

> [G] M. Grabda, M. Panigrahi, S. Oleszek, D. Kozak, F. Eckert, E. Shibata, T. Nakamura,
> COSMO-RS screening for efficient ionic liquid extraction solvents for NdCl3 and DyCl3,
> Fluid Phase Equilib. 383 (2014) 134–143. doi:10.1016/j.fluid.2014.10.018

---

## Metody, punkt „COSMO” (zastępuje cały punkt)

> • COSMO: granica przewodnika (ε = ∞). Promienie pierwiastków niemetalicznych — wartości
> zoptymalizowane dla BP_TZVP: H 1,30, C 2,00, N 1,83, O 1,72, Cl 2,05 Å. Dla metali
> TURBOMOLE podaje jedynie wartości oznaczone przez producenta jako „zgadywane” (Fe, Ni, Cu,
> Ag, Au 2,223; Sn 2,55; Al 2,153; Pb 2,36 Å), dlatego — za Grabdą i in. [G] — zastąpiono je
> promieniami z literatury: promień krystaliczny Shannona dla liczby koordynacyjnej 6 [7]
> pomnożony przez 2,00/0,88, co odtwarza wartości Kalvody i in. [6]. Użyte promienie: Ni(II)
> 1,89; Sn(IV) 1,89; Cu(II) 1,98; Fe(II) 2,09; Fe(III) 1,78; Al(III) 1,53; Au(III) 2,25;
> Ag(I) 2,93; Pb(II) 3,02; Au(I) 3,43 Å. Sn(II) nie ma promienia Shannona i zachowuje 2,55 Å;
> promienie Au pochodzą z ekstrapolacji Ahrensa. Jeden promień na metal i stopień utlenienia.
> Geometrie zoptymalizowano ponownie z tymi promieniami (start z geometrii BP_TZVP).

## Tabela etapów, wiersz „5+” (zastępuje)

> 5+ Promienie COSMO metali: produkcja przeniesiona na promienie z literatury (Shannon/Kalvoda,
> reguła Grabdy; poziom BP_TZVP_MR, ponowna optymalizacja 93 form). Przedział niepewności:
> promienie fabryczne, −10 % i +10 % na tej samej geometrii.

## 8.1 Pokrycie (zastępuje pierwszy akapit)

> Z 86 zaplanowanych form metali 77 jest zwalidowanych (Ag 7/8, Al 5/7, Au 11/12, Cu 9/11,
> Fe 15/16, Ni 7/8, Pb 8/8, Sn 15/16), 4 niezweryfikowane (gołe Al³⁺ i Fe³⁺, AlCl₃ oraz
> [AuCl₂(H₂O)₂]⁺ — mniejsze promienie skupiają ładunek i σ wychodzi poza zakres
> parametryzacji), a 5 nie ma poprawnego pliku (cu2_1_cl_5_wat, cu2_2_cl_4_wat,
> ag1_2_cl_2_wat, ni2_3_cl oraz goły Sn⁴⁺). Łącznie z solwentami 89 gatunków jest
> zwalidowanych przy BP_TZVP_MR. Zmiana promieni odblokowała formy Au: komunikat COSMOtherm
> o innym promieniu Au jest przy promieniach z literatury oczekiwany.

Uwaga do podpisu rys. 3: struktury pochodzą teraz z biblioteki BP_TZVP_MR (podpis: „z biblioteki
BP_TZVP_MR”).

## 8.7 (nowy tytuł: „Promień COSMO metalu”; zastępuje całą sekcję)

> Fabryczny zestaw TURBOMOLE nadaje Cu, Fe, Ni, Ag i Au ten sam „zgadywany” promień
> 2,223 Å, przez co gołe Cu²⁺, Fe²⁺ i Ni²⁺ dawały w S01 identyczne wartości
> (−33,36 kJ/mol). Produkcja używa więc promieni z literatury (rozdz. Metody), zgodnie z regułą
> Grabdy i in. [G]: promienie zoptymalizowane tam, gdzie istnieją, literaturowe dla
> pierwiastków bez parametru. Przy tych promieniach te same jony dają −40,8 (Cu), −37,5 (Fe)
> i −43,4 kJ/mol (Ni). Wartości niemetali zmieniły się o najwyżej 0,015 kJ/mol; wartości
> przeniesienia metali — o do 31,8 kJ/mol (goły Pb²⁺), a 13 z 726 zmieniło znak (m.in. goły
> Ag⁺, promień 2,223 → 2,93 Å).
>
> Ponieważ promienie z literatury też są przybliżeniem, każdą formę przeliczono w punkcie na
> tej samej geometrii z trzema innymi zestawami: fabrycznym, −10 % i +10 %. Wniosek uznajemy
> za odporny, gdy ma ten sam znak i wartość większą od RT we wszystkich czterech.
>
> Rysunek 9. Udział powierzchni COSMO przypadający na atom metalu dla 81 form z plikiem
> BP_TZVP_MR. Puste kółka (0 %): metal całkowicie przykryty ligandami — wynik nie może zależeć
> od jego promienia. Przykrytych jest 27 form (przy promieniach fabrycznych 21; −10 %: 30;
> +10 %: 25), głównie oktaedry Al, Fe, Ni i Sn(IV).
>
> Rysunek 9a (nowy). Profile σ gołych kationów: (a) promienie fabryczne, (b) promienie
> z literatury (produkcja); szare tło — woda, linie kropkowane — próg wiązania wodorowego
> ±σ_hb. Profil gołego jonu to pojedynczy pik przy σ ≈ −q/(4πr²), zależny tylko od ładunku
> i promienia. Przy promieniach fabrycznych Cu²⁺, Fe²⁺ i Ni²⁺ dają jeden wspólny pik
> (−3,2 e/nm²); przy promieniach z literatury rozchodzą się (Ni −4,4; Cu −4,0; Fe −3,6),
> a piki Pb²⁺ (−2,9 → −1,7) i Ag⁺ (−1,6 → −0,9) przesuwają się w stronę środka skali.
> Większość pików leży daleko poza zakresem typowym dla cząsteczek, dla których
> parametryzowano COSMO-RS (stąd ostrożność wobec gołych kationów; Al³⁺ i Fe³⁺ są
> niezweryfikowane z tego powodu).
>
> Wyniki: preferowany ośrodek jest ten sam we wszystkich czterech zestawach dla 73 z 77 form
> (wszystkie aniony i formy obojętne; zmienia się tylko dla odsłoniętych kationów z marginesem
> poniżej RT), a kolejność ośrodków w reakcjach wymiany — dla 55 z 58 reakcji. Porównania
> między metalami (DES minus woda, ten sam stopień utlenienia):
> • Cu(II), Fe(II), Ni(II) — nadal nierozróżnialne (1 odporna wartość na 132); różnice
> widoczne przy jednym zestawie promieni nie przetrwały przedziału;
> • przesunięcie w stronę chlorokompleksów wywołane przez DES: Pb > Sn(II) > {Cu, Fe, Ni},
> Au(I) > Ag(I), Fe(III) > Al(III).
>
> Zastrzeżenia: wszystkie formy Pb, Ag i Au oraz większość Sn(II) mają odsłonięty metal; dla
> Pb(II) COSMO-RS z jedną sferą hydratacyjną źle przewiduje liczbę koordynacyjną [6]; promienie
> Ag (CN 6 zamiast 2–4) i Au (Ahrens) są ekstrapolowane. Geometrie [Au(H₂O)₄]³⁺ i
> [Au(H₂O)₂]⁺ z poziomu BP_TZVP nie były minimami (ponowna optymalizacja obniżyła energię
> o 100,5 i 17,5 kJ/mol); wcześniej były wstrzymane, więc nie wpływa to na poprzednie wyniki.

## 8.8 Podsumowanie wniosków (zastępuje punkty 1–2; 3–5 bez zmian w treści)

> 1. S02 (ChCl:kwas malonowy) najsilniej przesuwa równowagi wymiany woda/chlorek
> w stronę chlorokompleksów — 54/54 reakcji, każdy metal i ładunek (z Au).
> 2. S03 (z glicyną i NaOH) przesuwa je najsłabiej — 52/54 (dwa remisy: 0,3 i 0,9 kJ/mol).
> 3. Anionowe chlorokompleksy są w S01, S02 i S04 korzystniejsze niż w czystej wodzie
> (44 z 63 wartości ujemnych).

(Pkt 5 można uzupełnić: wpływ H₂O₂ na formy metali — mediana 0,92, maks. 2,82 kJ/mol.)

Liczby „68 zwalidowanych form” w podpisach rys. 6 i 8 zmienić na 77; rysunki 1–4 i schemat 1
są przeliczone dla BP_TZVP_MR (pliki w załączniku).

## 9 Ograniczenia (zastępuje dwa punkty)

> • Promienie metali pochodzą z literatury (Shannon/Kalvoda), nie z dopasowania do danych
> eksperymentalnych; porównania między metalami są diagnostyczne i podawane tylko wtedy,
> gdy przetrwają przedział promieni (fabryczne, ±10 %).
> • Jedna struktura na formę metalu, jedna parametryzacja (BP_TZVP z promieniami metali
> z literatury); FINE niezakwalifikowany.

## 10 Co dalej? (zastępuje punkty 1 i 5)

> 1. Odpowiedzi BIOVIA: pytania o FINE (wersja TURBOMOLE użyta dla COSMObase, pliki .energy
> dla jonów). Pytanie o domyślny promień Au straciło znaczenie — formy Au liczymy
> z promieniem z literatury.
>
> 5. Test, który mógłby wskazać lepsze promienie metali: stałe trwałości kompleksów
> chlorkowych w wodzie (np. CuCl⁺, NiCl⁺, PbClₙ, AgCl₂⁻), wymagające optymalizacji
> i częstości w fazie gazowej. Ryzyko: typowe błędy takich obliczeń (10–20 kJ/mol [11])
> mogą przewyższyć różnice między zestawami promieni.

---

## Akapit dla klienta

> W obliczeniach COSMO-RS dla metali zastosowaliśmy promienie wnęki COSMO z literatury
> zamiast domyślnych wartości programu. Producent oznacza domyślne promienie metali jako
> „zgadywane”, a Cu, Fe, Ni, Ag i Au mają w nich ten sam promień, przez co model nie
> odróżniał np. jonów miedzi, żelaza i niklu. Postąpiliśmy tak jak Grabda i in. (Fluid Phase
> Equilib. 2014) w obliczeniach dla chlorków neodymu i dysprozu: promienie zoptymalizowane przez
> producenta zachowaliśmy dla pierwiastków, które je mają (H, C, N, O, Cl), a dla metali
> przyjęliśmy promienie oparte na promieniach jonowych Shannona, w tej samej skali co Kalvoda
> i in. (2024). Wszystkie struktury przeliczono z nowymi promieniami. Główne wnioski się nie
> zmieniły: ChCl:kwas malonowy (S02) najsilniej sprzyja tworzeniu chlorokompleksów metali,
> a formulacja z glicyną i NaOH (S03) najsłabiej. Dodatkowo mogliśmy włączyć do analizy złoto
> (11 form). Każdy wniosek sprawdziliśmy też przy promieniach zmienionych o ±10 % i przy
> wartościach domyślnych; raportujemy tylko te, które się przy tym nie zmieniają. Porównania
> między metalami traktujemy ostrożnie: odporna jest kolejność Pb > Sn(II) > {Cu, Fe, Ni}
> oraz Au(I) > Ag(I), natomiast Cu, Fe i Ni pozostają w tym modelu nierozróżnialne.
