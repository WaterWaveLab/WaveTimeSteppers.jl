// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#import "methods.typ": coefficients

= The long tables of coefficients <long-tables>

@tsitouras-table to @verner9-table complete @lawson-tables, giving the high-order explicit Runge–Kutta pairs of @Tsitouras2011 and @Verner1978 used with the integrating factor of @Lawson1967. A row gives the number of a stage, its node $c_j$ and the coefficients $a_(j l)$ that differ from zero. The last two rows hold the weights $b_j$ of the result and $b_j^star$ of its companion. All numbers but those of @Tsitouras2011 (recomputed from the order conditions and simplifying assumption (2), p. 771) are exact. The tests of the library compare every entry with the coefficients in its code, and check Butcher's rooted-tree order conditions #cite(<Hairer1993a>, supplement: [pp. 153--154], form: "normal") for both formulas.

#figure(kind:table,placement:none,coefficients("stagesTsitouras"),caption:[The pair #name("LawsonTsit54") of orders five and four from #cite(<Tsitouras2011>, supplement: [p. 772]), rounded to twenty digits.]) <tsitouras-table>

#figure(kind:table,placement:none,coefficients("stagesVerner6"),caption:[The pair `LawsonVerner(6)` of orders six and five from #cite(<Verner1978>, supplement: [p. 786]). Stages 6 and 7 stand in the reverse order in the original paper.]) <verner6-table>

#figure(kind:table,placement:none,coefficients("stagesVerner7"),caption:[The pair `LawsonVerner(7)` of orders seven and six from #cite(<Verner1978>, supplement: [p. 787]).]) <verner7-table>

#figure(kind:table,placement:none,coefficients("stagesVerner8"),caption:[The pair `LawsonVerner(8)` of orders eight and seven from #cite(<Verner1978>, supplement: [p. 788]).]) <verner8-table>

#figure(kind:table,placement:none,coefficients("stagesVerner9"),caption:[The pair `LawsonVerner(9)` of orders nine and eight from #cite(<Verner1978>, supplement: [p. 789]).]) <verner9-table>
