# 0030: The PED file is checked, and parent links join families

Date: 2026-12-21. Status: accepted (project owner).

## Context

On a 980-sample genome in multi-generational pedigrees (docs/validation.md
has none of it yet), a PED built from the study's master pedigree put 101
parents under a different family ID from their children: spouses who
married in, kindreds joined by marriage. Expected relatedness was computed
only within a family ID (`kinship.pedigree_relations`), so those parents,
and every grandparent, aunt and half-sibling through them, were expected
to be unrelated. The run reported 1,310 pairs contradicting the pedigree
and dropped 53 genuine trios from transmission. Joining families by their
parent links explained 1,298 of the 1,310. Nothing told the user the file
was at fault.

## Decision

1. **Checks** (`vcq.scan.pedfile.ped_issues`), on the file alone, before
   any genotype is read, each `{key, count, examples, text}`:
   `cross_family` (a parent under another family ID), `parent_sex` (a
   father coded female, a mother coded male), `duplicate_id`, `loop` (a
   parent link that makes someone their own ancestor), `parent_no_row`
   (a parent named without a row), `not_in_ped` (VCF samples the PED does
   not list; they are founders). They run whenever `--ped` is given, with
   or without the relatedness check.
2. **Reported** as `pedigree_check.ped_issues` (JSON schema 17, additive),
   as red flags keyed `ped_<key>` in the headline and terminal summary,
   and as a table in the report's Relatedness tab.
3. **Parent links join families.** Expected relatedness is computed within
   pedigrees connected by parent links, not by family ID: a parent link is
   explicit, and a family ID that splits it is a filing error. Links that
   close a loop are dropped from the kinship recursion (which assumes
   none). Trios never depended on family IDs and are unchanged.

## Consequences

- A user who meant family IDs to keep two pedigrees apart gets them joined
  wherever a parent links them; the `cross_family` flag says so.
- Pairs within one family ID but with no parent path between them are
  still expected unrelated, as before.
