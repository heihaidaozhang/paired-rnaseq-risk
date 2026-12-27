"""Audit which numerical checks survive population-level provenance review.
All trial links and the GSE58558 identification are curated inputs. No names or
cross-study personal identifiers are required or inferred. No models are fitted.
"""
from pathlib import Path as P
import pandas as pd
def provenance():
    folder=P('payload') if P('payload/population_review.csv').is_file() else P('checks')
    roster=pd.read_csv(folder/'study_selection.csv',keep_default_na=False)
    history=pd.read_csv(folder/'lineage_catalogue.csv',keep_default_na=False)
    selected=pd.read_csv(folder/'population_review.csv',keep_default_na=False)
    assert selected.series.is_unique and roster.series.equals(selected.series)
    assert history.series.is_unique and set(history.series)&set(selected.series)=={'GSE154200'}
    assert all(set(a.split('|'))==set(b.split('|')) for a,b in zip(selected.articleIDs,roster.primaryPublications))
    assert len(history)==321 and history.inFirstInventory.sum()==277
    informed=set()
    for k in ('publicProjects','linkedArticles','registryMentions'):
        informed.update(t for x in history[k] for t in x.split('|') if t)
    outcomes={}
    for x,r in zip(selected.itertuples(),roster.itertuples()):
        e=int(x.series[3:])
        if x.classification=='source':
            assert e==154200
            continue
        assert r.project not in informed and not (set(x.articleIDs.split('|'))&informed)
        assert not x.registry or x.registry not in informed
        assert all(int(f)==0 for f in (r.commonPublicIDsWithPast,r.commonPublicIDsWithinStudySet,r.exactDuplicatedColumnsWithinStudySet))
        assert x.classification in {'external','overlap'}
        if x.classification=='overlap':
            assert e==65832 and x.linkedSeries=='GSE58558' and x.linkedSeries in set(history.series)
        outcomes[e]=x.classification=='external'
    assert len(outcomes)==11 and sum(outcomes.values())==10
    return outcomes
def study_totals():
    x=provenance()
    p=pd.read_csv('results/participation.csv')
    assert set(x)==set(p.study)
    p=p.assign(eligibleExternal=p.study.map(x))
    blocks=['external','transport','added','followup']
    assert set(blocks)==set(p.role)
    totals=[]
    for k in blocks+['all']:
        z=p if k=='all' else p[p.role==k]
        a=z[z.eligibleExternal]
        totals.append(dict(role=k,scheduledStudies=len(z),externalStudies=len(a),
            scheduledPairs=z.pairs.sum(),externalPairs=a.pairs.sum(),firstExternal=a.firstDistinct.sum(),
            mainExternal=a.mainDistinct.sum(),plannedSensitivityExternal=a.lockedWithSensitivity.sum()))
    assert list(totals[-1].values())[1:]==[11,10,1267,1248,660,1187,1247]
    return pd.DataFrame(totals),x
if __name__=='__main__':print(study_totals()[0].to_string(index=False))
