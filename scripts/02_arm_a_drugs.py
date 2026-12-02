# scripts/02_arm_a_drugs.py

import pandas as pd
import requests

# Load processed/arm_a_validated_targets.csv
df = pd.read_csv("processed/arm_a_validated_targets.csv")

# Select priority genes
priority_genes = df[(df['os_cox_hr'] > 1.0) | ((df['tumor_minus_normal'] > 0.5) & (df['mw_p'] < 0.01))]
priority_genes = priority_genes['symbol'].tolist()
priority_genes.extend(['AKT1', 'EGFR', 'IL6', 'CA9', 'PRKDC', 'HIF1A', 'ATM', 'ATR', 'CHEK1'])
priority_genes = list(set(priority_genes))
print(priority_genes)

# Query DGIdb 5.0 GraphQL API
query = '''query($names: [String!]!) {
  genes(names: $names) {
    nodes {
      name
      interactions {
        drug {
          name
          conceptId
          approved
          antiNeoplastic
        }
        interactionScore
        interactionTypes {
          type
          directionality
        }
        sources {
          sourceDbName
        }
      }
    }
  }
}'''

variables = {
  "names": priority_genes
}

response = requests.post("https://dgidb.org/api/graphql", json={'query': query, 'variables': variables}, timeout=30)
response.raise_for_status()
data = response.json()
if data.get("errors"):
    raise RuntimeError(f"DGIdb GraphQL errors: {data['errors']}")

# Flatten results
interactions = []
for node in data['data']['genes']['nodes']:
    for interaction in node.get('interactions') or []:
        gene = node['name']
        drug_name = interaction['drug']['name']
        concept_id = interaction['drug'].get('conceptId')
        approved = bool(interaction['drug'].get('approved'))
        anti_neoplastic = bool(interaction['drug'].get('antiNeoplastic'))
        interaction_score = interaction['interactionScore']
        interaction_types = [t.get('type') for t in (interaction.get('interactionTypes') or []) if t.get('type')]
        directions = [t.get('directionality') for t in (interaction.get('interactionTypes') or []) if t.get('directionality')]
        if any(d.lower() == 'inhibitory' for d in directions) or any('inhibitor' in t.lower() or 'antagonist' in t.lower() or 'blocker' in t.lower() or 'antibody' in t.lower() for t in interaction_types):
            types_str = '; '.join(sorted(set(interaction_types)))
            directionality_str = '; '.join(sorted(set(directions)))
            sources_str = '; '.join(sorted({s.get('sourceDbName', '') for s in interaction['sources'] or [] if s.get('sourceDbName')}))
            interactions.append((gene, drug_name, concept_id, approved, anti_neoplastic, interaction_score, types_str, directionality_str, sources_str))

# Deduplicate by (gene, drug_name), keep highest interaction_score
interactions = sorted(interactions, key=lambda x: (bool(x[3]), float(x[5]) if x[5] is not None else -1.0), reverse=True)
unique_interactions = []
seen = set()
for gene, drug_name, concept_id, approved, anti_neoplastic, interaction_score, types_str, directionality_str, sources_str in interactions:
    key = (gene, drug_name)
    if key not in seen:
        seen.add(key)
        unique_interactions.append((gene, drug_name, concept_id, approved, anti_neoplastic, interaction_score, types_str, directionality_str, sources_str))

# Save to processed/arm_a_sensitizer_drugs.csv
df_output = pd.DataFrame(unique_interactions, columns=['gene', 'drug_name', 'concept_id', 'approved', 'anti_neoplastic', 'interaction_score', 'interaction_types', 'directionality', 'sources'])
df_output.to_csv("processed/arm_a_sensitizer_drugs.csv", index=False)

# Print total interactions found, count of approved inhibitors, and top 15 approved inhibitors
total_interactions = len(unique_interactions)
approved_inhibitors = [x for x in unique_interactions if x[3]]
count_approved_inhibitors = len(approved_inhibitors)
top_15_approved_inhibitors = approved_inhibitors[:15]

print(f"Total interactions found: {total_interactions}")
print(f"Count of approved inhibitors: {count_approved_inhibitors}")
print("Top 15 approved inhibitor candidates:")
for inhibitor in top_15_approved_inhibitors:
    print(f"Gene: {inhibitor[0]}, Drug: {inhibitor[1]}, Concept ID: {inhibitor[2]}, AntiNeoplastic: {inhibitor[4]}, Score: {inhibitor[5]}, Types: {inhibitor[6]}")
