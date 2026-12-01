# Multistate-analysis-vascular-access-DOMESTICO
The aim of this study was to compare the hazard of vascular access-related complications between twice-weekly and thrice-weekly HD schedules. 

It has been published and can be cited as: van Lieshout T, Roos S, Abrahams A et al. Reduced Arteriovenous Access Complications in Twice-Weekly Hemodialysis: A Multistate Analysis Kidney International Reports, 2026; 12 https://doi.org/10.1016/j.ekir.2026.107157

Code has also been made online in the supplemental files of this publication.

Overall methological approach is nicely summarized in this figure, and it is  also useful to outline here to better understand the code:
<img width="621" height="408" alt="image" src="https://github.com/user-attachments/assets/790c978d-6581-423a-97f4-74c18cdf219a" />
Directly cited from the publication (https://doi.org/10.1016/j.ekir.2026.107157):  "Multistate Markov model for recurrent vascular access-related complications.(a). Possible transitions in the Markov multistate
model. This recurrent multistate Markov model includes five possible states (labeled 1–5). Transitions between states are represented by the
arrows. The transition from state 1 to state 2 (solid black arrow) represents the occurrence of an AV access-related complication, whereas the
transition from state 3 to state 4 (solid black arrow) reflects the occurrence of a catheter-related complication. The censored state is modeled
as an absorbing state, indicating that no further transitions are possible once this state is entered. Censoring occurred in cases of transition to
PD, kidney transplantation, death, withdrawal from the study, or a change in dialysis frequency to any regimen other than twice- or thriceweekly HD. (b) Example of patient transitions during follow-up and their handling in the analysis. This example shows how a patient may
undergo several transitions during the follow-up. This patient starts with an AV access, and develops an AV complication registered at 6
months. This will be attributed to twice-weekly HD. Afterwards, the patient switches to a catheter at 12 months and the dialysis frequency is
increased to thrice-weekly HD. At 24 months, the patient has a catheter-related infection, which will be attributed to thrice-weekly HD. At 30
months, a catheter is exchanged. This exchange is not included in the hazard ratio for catheter-related complications, as we only evaluated
transitions from state 1 to state 2 or from state 3 to state 4. AV, arteriovenous; HD, hemodialysis; PD, peritoneal dialysis."
