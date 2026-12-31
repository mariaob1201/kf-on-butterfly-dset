# Twenty years of counting butterflies

For two decades, people across the United States have walked the same paths, summer after summer, and written down every butterfly they saw. [Henry and colleagues](https://www.nature.com/articles/s41597-025-05513-8) gathered those notebooks into one public dataset: **1.3 million records from about 90,000 surveys, 2000 to 2020**.

This is what we found when we went looking through it.

## Where the counting happened

![Map of the United States. Ohio and Massachusetts have the most surveys. Mapped sites cluster in the Midwest, Colorado and California.](output/blog/map.png)

The country is not covered evenly. Massachusetts, Ohio and Illinois account for most of the surveys, while some states have only a handful.

*Circles show the 1,101 sites with published coordinates. Many are rounded to protect the location, which is why Chicago-area sites pile into one large circle. Massachusetts has no circles because its coordinates are not published.*

## What the data looks like

Here is one site in Illinois, over one summer. Each dot is a visit.

![Monarch counts at one site in 2012, ranging from zero to four per visit.](output/blog/one_season.png)

Four Monarchs one day, none two weeks later. A single count says very little. To compare years, we add up the shaded area and get one number per site per summer.

Then come the traps:

- **People change, not just butterflies.** Sites join and drop out, and some start their season earlier than others. We correct for both, or a new survey site could look like a population boom.
- **Zeros matter.** A visit with no Monarchs is information, so we put those back in where the records leave them out.
- **Some numbers are hard to believe.** One Massachusetts entry from 2010 lists 1,050,000 Cabbage Whites. The questions below use only the regular, repeated surveys.

One pattern showed up early. **In Ohio, warm springs bring early butterflies**: about 4 or 5 days earlier for each extra degree Celsius.

![Each dot is a year. Warmer springs have earlier flight; 2010 and 2012 are the warmest and earliest.](output/blog/warm_springs.png)

Two very warm years, 2010 and 2012, carry much of that evidence, so we would like to see more warm springs before trusting the exact number.

## Question 1: Which butterflies are winning and losing?

We followed 74 species in Ohio and 54 in Illinois. We only call a species a clear loser if both states agree.

![Yearly change for four species, and the Cabbage White falling over time in both states.](output/blog/losers.png)

**Three species are clearly losing in both states:**

| | Ohio, per year | Illinois, per year |
|---|---|---|
| European Skipper | -7.0% | -8.3% |
| Common Wood-Nymph | -4.0% | -9.5% |
| Cabbage White | -4.5% | -5.5% |

These are not rare, delicate species. The Cabbage White is one of the most common butterflies in the data, and both it and the European Skipper were brought to North America from Europe. When even the tough ones decline, it is worth paying attention.

**No species is clearly winning.** The average species fell by about 2% a year in both states, though in Ohio that average is uncertain enough that zero is still possible. An [earlier study of the Ohio surveys](https://pmc.ncbi.nlm.nih.gov/articles/PMC6615595) also found a 2% yearly drop in total butterflies, and lists the same three species as declining.

**And the Monarch?** Its numbers swing so wildly that we cannot see a clear trend in either state. That is not proof it is fine: the earlier Ohio study, which starts in 1996, found a clear decline.

## Question 2: What happened in 2013 and 2016?

Both were terrible Monarch years, with roughly 70 to 75% fewer than expected. We asked a simple question: was it only them?

![In 2013 most species were below normal. In 2016 most were above normal, but the Monarch was far below.](output/blog/bad_years.png)

**In 2013, almost everyone suffered.** Four out of five species were below normal, and it was the worst year of the whole period in both states. It came right after the extreme heat and drought of 2012. The Monarch was hit second hardest of 48 species. That winter, the Monarch colonies in Mexico covered [the smallest area on record](https://www.worldwildlife.org/news/stories/eastern-migratory-monarch-butterfly-populations-decrease-by-59-in-2024/).

**In 2016, most butterflies were fine.** Only about a third were below normal, yet the Monarch was again second from the bottom. Close to it were the Painted Lady and the American Snout, which also move north into the Midwest from warmer places. So the trouble was probably not in Ohio or Illinois, but somewhere along the journey. One suspect is a late-winter storm that [may have killed more than 40% of the Monarchs](https://www.theweathernetwork.com/en/news/weather/forecasts/good-news-for-the-monarch-butterflies-for-a-change-heres-what-happened) at their largest winter site in Mexico.

We cannot prove either cause with this data. But two crashes that look identical if you only watch Monarchs turn out to be different stories once you look at their neighbors.

## Can we predict next summer?

Last question: standing on 1 June, can we forecast how many Monarchs a site will see that season?

We tested eight methods on 1,250 past forecasts, from "same as last year" to two modern AI models, [TabPFN](https://priorlabs.ai) and Google's [TimesFM](https://github.com/google-research/timesfm). No method was allowed to peek at the year it was predicting.

![Forecast error for eight methods, and predictions against what happened. The Kalman filter has the lowest error; all models miss 2013 and 2016.](output/blog/forecasts.png)

**The simplest serious model did best.** A Kalman filter, an idea from the 1960s, had the lowest error. It learns how noisy each count is and doesn't overreact to one good or bad year. TabPFN came close enough that we cannot call a winner between them. TimesFM struggled at sites with only a few years of history, but did as well as the best at sites with more than ten.

**Every model missed 2013 and 2016.** Now we know why that is no surprise. The models saw each site's past, and some saw the spring weather. None saw what happened in Mexico.

*We ran an older TabPFN version (v2) on a laptop. The newest one, TabPFN-4, has not been tested here.*

## What we take from this

1. **Common butterflies are declining too**, and two states tell the same story.
2. **Look at the neighbors.** Comparing species told us more about the Monarch's bad years than any amount of Monarch data.
3. **Better information may beat a bigger model.** The next thing to try is not a fancier AI, but adding how many Monarchs survived the winter.

These are patterns, not proof of cause, and the species results come from two states, not the whole country.

---

*Want to dig deeper? The [README](README.md) has the methods and uncertainty, and the notebooks show each step: [the forecasting task](notebooks/01_forecasting_task.ipynb), [all model predictions](notebooks/04_model_predictions.ipynb), [flight timing](notebooks/05_phenology.ipynb), and [winners and losers](notebooks/06_winners_and_losers.ipynb).*
