//! The pedigree table: family, person, father, mother, sex, affected.
//! Sex 1 male, 2 female; affected 1 unaffected, 2 affected; 0 means
//! not sequenced (parents) or unknown.
use crate::io::{read_lines, Res};

#[derive(Clone)]
pub struct Person {
    pub family: String,
    pub id: String,
    pub father: String,
    pub mother: String,
    pub sex: String,
    pub phenotype: String,
}

pub struct Ped {
    pub persons: Vec<Person>,
    pub families: Vec<String>,
}

impl Ped {
    pub fn read(path: &str) -> Res<Ped> {
        let mut persons = Vec::new();
        let mut families: Vec<String> = Vec::new();
        for l in read_lines(path)? {
            let t = l.trim();
            if t.is_empty() || t.starts_with('#') {
                continue;
            }
            let f: Vec<&str> = t.split_whitespace().collect();
            if f.len() < 6 {
                return Err(format!("{}: pedigree row with fewer than 6 columns", path));
            }
            if !families.iter().any(|x| x == f[0]) {
                families.push(f[0].to_string());
            }
            persons.push(Person {
                family: f[0].into(), id: f[1].into(), father: f[2].into(),
                mother: f[3].into(), sex: f[4].into(), phenotype: f[5].into(),
            });
        }
        if persons.is_empty() {
            return Err(format!("{} holds no people", path));
        }
        Ok(Ped { persons, families })
    }

    pub fn members(&self, family: &str) -> Vec<&Person> {
        self.persons.iter().filter(|p| p.family == family).collect()
    }

    /// PriVA: the proband is the first affected person of the family.
    pub fn proband(&self, family: &str) -> Option<&Person> {
        self.persons.iter().find(|p| p.family == family && p.phenotype == "2")
    }

    pub fn person(&self, id: &str) -> Option<&Person> {
        if id.is_empty() || id == "0" {
            return None;
        }
        self.persons.iter().find(|p| p.id == id)
    }
}
