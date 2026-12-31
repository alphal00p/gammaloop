//! What GammaLoop refuses about the counterterms of a model that states its regularization.

use std::collections::HashSet;

use color_eyre::Result;
use eyre::eyre;
use feynkit_model::Coupling;
use symbolica::atom::{AtomCore, Symbol};

use super::Graph;

impl Graph {
    /// The symbols of the numerators, the factors and the masses, which a DOT file can state. The
    /// reader of such a file refuses a number with names in it, `coeff(...)`. A program can put one
    /// into a graph, so they are searched too.
    fn symbols(&self) -> HashSet<Symbol> {
        let vertices = self.underlying.iter_nodes();
        let edges = self.underlying.iter_edges();
        let masses = self.underlying.iter_edges();
        (vertices.map(|(_, _, vertex)| vertex.num.value.expression()))
            .chain(edges.map(|(_, _, edge)| edge.data.num.value.expression()))
            .chain([
                self.global_prefactor.num.expression(),
                self.global_prefactor.projector.expression(),
                &self.overall_factor,
            ])
            .flat_map(|expression| expression.get_all_symbols(true))
            .chain(masses.flat_map(|(_, _, edge)| {
                let mass = edge.data.particle.mass_atom(&self.model);
                mass.get_all_symbols(true)
            }))
            .collect()
    }

    /// A coupling with this property, and where it is: in a vertex rule, or by its symbol. A vertex
    /// of a DOT file can have a rule, a numerator of its own, or both.
    fn find_coupling(
        &self,
        symbols: &HashSet<Symbol>,
        property: impl Fn(&Coupling) -> bool,
    ) -> Result<Option<(String, &Coupling)>> {
        for (_, _, vertex) in self.underlying.iter_nodes() {
            let Some(id) = vertex.vertex_rule else {
                continue;
            };
            let rule = self.model.vertex_rule_by_id(id)?;
            for &coupling in rule.couplings.iter().flatten().flatten() {
                let coupling = self.model.coupling_by_id(coupling)?;
                if property(coupling) {
                    let (vertex, name, role) = (&vertex.name.value, &rule.name, rule.role);
                    let place =
                        format!("vertex '{vertex}' has the rule '{name}' of role \"{role}\"");
                    return Ok(Some((place, coupling)));
                }
            }
        }
        let place = "a numerator, a projector, a factor or a mass has the symbol of a coupling";
        let symbol = |coupling: &Coupling| self.model.scalar_symbol(&coupling.name);
        Ok((self.model.couplings().iter())
            .filter(|coupling| property(coupling))
            .find(|coupling| symbol(coupling).is_some_and(|symbol| symbols.contains(&symbol)))
            .map(|coupling| (place.to_owned(), coupling)))
    }

    /// Refuse a graph with a power of the regulator other than 0. Such a coupling has no number, and
    /// the pole part of a loop is taken before the couplings are put in: of (a/ε + b)(c/ε), the
    /// product b c/ε would be lost.
    pub(super) fn validate_regulator(&self) -> Result<()> {
        let Some(stated) = self.model.regularization() else {
            return Ok(());
        };
        let (graph, epsilon, symbols) = (&self.name, &stated.epsilon, self.symbols());
        let pole = self.find_coupling(&symbols, Coupling::depends_on_regulator)?;
        if let Some((place, coupling)) = pole {
            let powers = coupling.laurent.iter().flat_map(|terms| terms.keys());
            let powers: Vec<_> = powers.map(ToString::to_string).collect();
            let (coupling, powers) = (&coupling.name, powers.join(", "));
            return Err(eyre!(
                "GammaLoop has no value for graph '{graph}': {place}, and the coupling '{coupling}' has the powers {powers} of the regulator '{epsilon}'"
            ));
        }
        if symbols.contains(&stated.symbol()) {
            return Err(eyre!(
                "GammaLoop has no value for graph '{graph}': a numerator, a projector, a factor or a mass has the regulator '{epsilon}'"
            ));
        }
        Ok(())
    }

    /// Refuse a counterterm whose model states the scheme of its finite part. Its value belongs to
    /// loop diagrams with that treatment of γ5 and of the indices, and with the subtraction of its
    /// author. No setting of GammaLoop is known to give the same, also not the one of the same name:
    /// for a loop with γ5 it adds a finite renormalization of its own.
    pub fn validate_counterterm_scheme(&self) -> Result<()> {
        let scheme = self.model.regularization().and_then(|stated| stated.scheme);
        let (Some(scheme), Some(order)) = (scheme, self.model.loop_counterterm_order()) else {
            return Ok(());
        };
        let counterterm =
            |coupling: &Coupling| coupling.orders.get(&order.name).is_some_and(|&n| n > 0);
        let Some((place, coupling)) = self.find_coupling(&self.symbols(), counterterm)? else {
            return Ok(());
        };
        Err(eyre!(
            "graph '{}' has a counterterm of the scheme {}, which the model states: {place}, and the coupling '{}' has the power {} of '{}'. The finite part of such a counterterm belongs to one computation of the loop diagrams, and no `uv.lorentz_scheme` of GammaLoop is known to repeat it",
            self.name,
            scheme.as_str(),
            coupling.name,
            coupling.orders[&order.name],
            order.name
        ))
    }
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use feynkit_generator::{GraphGroupingOptions, Grouping, Loops, Orders, Process, Request};
    use serde_json::{Value, json};
    use spenso::algebra::complex::Complex;
    use symbolica::state::State;

    use super::*;
    use crate::GammaLoopContextContainer;
    use crate::initialisation::test_initialise;
    use crate::model::{InputParamCard, Model, ModelGammaLoopExt, UFOSymbol};
    use crate::processes::{GraphGenerationStats, ProcessDefinition};
    use crate::settings::GlobalSettings;
    use crate::settings::global::GenerationSettings;
    use crate::utils::{F, vakint};
    use crate::uv::UVgenerationSettings;
    use crate::uv::approx::CutStructure;
    use crate::uv::lorentz::UvLorentzScheme;

    /// phi^4 and its one-loop counterterm: the pole of minimal subtraction, and a finite part. The
    /// couplings of the counterterms are put at `place` among the three.
    fn phi4(scheme: Option<&str>, place: usize) -> Value {
        let mut file: Value = serde_json::from_str(&Model::phi4().to_json().unwrap()).unwrap();
        file["schema_version"] = json!(2);
        file["regularization"] = json!({"epsilon": "eps"});
        if let Some(scheme) = scheme {
            file["regularization"]["scheme"] = json!(scheme);
        }
        let order = json!({
            "name": "CT", "expansion_order": 99, "hierarchy": 1, "kind": "loop_counterterm"
        });
        file["orders"].as_array_mut().unwrap().push(order);
        let half = json!({
            "name": "half", "lhablock": null, "lhacode": null, "nature": "internal",
            "parameter_type": "real", "value": null, "expression": "lam/2"
        });
        file["parameters"].as_array_mut().unwrap().push(half);
        for (name, role, power, coefficient) in [
            ("FINITE", "ct_finite", 0, "-1𝑖*lam*half/(8*pi^2)"),
            ("POLE", "ct_singular", -1, "-3𝑖*lam^2/(32*pi^2)"),
        ] {
            let coupling = json!({
                "name": name, "expression": format!("({coefficient})*eps^({power})"),
                "orders": [["SCALAR", 2], ["CT", 1]], "value": null,
                "laurent": {"variable": "eps", "terms": {power.to_string(): coefficient}}
            });
            file["couplings"]
                .as_array_mut()
                .unwrap()
                .insert(place.min(1), coupling);
            let mut rule = file["vertex_rules"][0].clone();
            rule["name"] = json!(format!("V_{name}"));
            rule["couplings"] = json!([[name]]);
            rule["role"] = json!(role);
            rule["loop_order"] = json!(1);
            file["vertex_rules"].as_array_mut().unwrap().push(rule);
        }
        file
    }

    fn read(file: &Value) -> Model {
        Model::from_json(&file.to_string()).unwrap()
    }

    /// The scattering of two scalars with these attributes of the vertex and of the graph.
    fn tree(vertex: &str, graph: &str) -> String {
        format!(
            r#"digraph tree {{
                {graph}
                ext [style=invis];
                a [{vertex}];
                ext -> a [particle=phi]; ext -> a [particle=phi];
                a -> ext [particle=phi]; a -> ext [particle=phi];
            }}"#
        )
    }

    /// The same with one loop. Only the first vertex has the attributes.
    fn bubble(vertex: &str) -> String {
        format!(
            r#"digraph bubble {{
                ext [style=invis];
                a [{vertex}];
                ext -> a [particle=phi]; ext -> a [particle=phi];
                a -> b [particle=phi lmb_id=0]; a -> b [particle=phi];
                b -> ext [particle=phi]; b -> ext [particle=phi];
            }}"#
        )
    }

    /// The graph with one loop, with these attributes of a line in it.
    fn inner(line: &str) -> String {
        bubble("").replace("lmb_id=0", &format!("lmb_id=0 {line}"))
    }

    /// The one graph of the text, or the error.
    fn import(text: &str, model: &Model) -> Result<Graph, String> {
        let graphs = Graph::from_dot(text, model).map_err(|error| format!("{error:?}"))?;
        let [graph] = <[Graph; 1]>::try_from(graphs).ok().expect("one graph");
        Ok(graph)
    }

    /// The values of the other couplings and of the internal parameter do not depend on the place of
    /// the coupling with a pole. They are -i lam, -i lam^2/(16 pi^2) and lam/2 at lam = 1/2.
    #[test]
    fn a_coupling_with_a_pole_is_left_out_of_the_values() {
        test_initialise().unwrap();
        for place in 0..2 {
            let mut model = read(&phi4(None, place));
            let mut card = InputParamCard::<F<f64>>::new();
            card.insert(UFOSymbol::from("lam"), Complex::new(F(0.5), F(0.0)));
            model.apply_param_card(&card).unwrap();
            let value = |name: &str| model.coupling(name).unwrap().value;
            for (name, expected) in [
                ("SCALAR_COUPLING", -0.5),
                ("FINITE", -0.001_583_143_494_411),
            ] {
                let value = value(name).unwrap();
                assert!(
                    value.re == 0.0 && (value.im - expected).abs() < 1.0e-14,
                    "{name}: {value:?}"
                );
            }
            assert_eq!(value("POLE"), None);
            let half = model.parameter("half").unwrap().value.unwrap();
            assert_eq!((half.re, half.im), (0.25, 0.0));
        }
    }

    /// A pole has no value here, whether a rule, a numerator, a factor or a mass has it.
    #[test]
    fn a_graph_with_a_pole_is_refused() {
        test_initialise().unwrap();
        let model = read(&phi4(None, 0));
        let rule = "vertex 'a' has the rule 'V_POLE' of role \"ct_singular\"";
        let symbol = "a numerator, a projector, a factor or a mass has the symbol of a coupling";
        let regulator = "a numerator, a projector, a factor or a mass has the regulator 'eps'";
        let powers = "the coupling 'POLE' has the powers -1 of the regulator 'eps'";
        for (text, expected) in [
            (tree("int_id=V_POLE", ""), vec![rule, powers]),
            (bubble("int_id=V_POLE"), vec![rule, powers]),
            (tree(r#"int_id=V_POLE num="1""#, ""), vec![rule, powers]),
            (tree(r#"num="POLE""#, ""), vec![symbol, powers]),
            (tree(r#"num="UFO::POLE""#, ""), vec![symbol, powers]),
            (tree("", r#"num="POLE";"#), vec![symbol, powers]),
            (tree("", r#"projector="POLE";"#), vec![symbol, powers]),
            (
                tree("", r#"overall_factor="UFO::POLE";"#),
                vec![symbol, powers],
            ),
            (tree(r#"num="1𝑖/eps""#, ""), vec![regulator]),
            (tree("", r#"num="eps";"#), vec![regulator]),
            (tree("", r#"projector="eps";"#), vec![regulator]),
            (tree("", r#"overall_factor="UFO::eps";"#), vec![regulator]),
            (inner(r#"num="POLE""#), vec![symbol, powers]),
            (inner(r#"num="1/eps""#), vec![regulator]),
            (inner(r#"mass="POLE""#), vec![symbol, powers]),
        ] {
            let error = import(&text, &model)
                .err()
                .unwrap_or_else(|| panic!("{text}"));
            for part in [vec!["GammaLoop has no value for graph"], expected].concat() {
                assert!(error.contains(part), "{text}\n{error}");
            }
        }
        // The evaluator of a mass is made before that check, and has no value for these names.
        for (mass, name) in [("eps", "eps"), ("1/eps", "eps"), ("2*POLE", "POLE")] {
            let error = import(&inner(&format!(r#"mass="{mass}""#)), &model);
            let error = error.err().unwrap_or_else(|| panic!("{mass}"));
            let expected = format!("{name} is not in a parameter map");
            assert!(error.contains(&expected), "{mass}\n{error}");
        }
        import(&inner(r#"num="FINITE" mass="lam""#), &model).unwrap();
        for vertex in ["", "int_id=V_FINITE", r#"num="FINITE""#] {
            for text in [tree(vertex, ""), bubble(vertex)] {
                import(&text, &model).unwrap();
            }
        }
        // A name of the user, in a model that has no regulator.
        import(&tree(r#"num="eps""#, ""), &Model::phi4()).unwrap();
    }

    /// A program can change a graph after the import, and save it.
    #[test]
    fn a_saved_graph_with_a_pole_is_refused() {
        test_initialise().unwrap();
        let model = Arc::new(read(&phi4(None, 0)));
        let mut graph = import(&tree("", ""), &model).unwrap();
        let saved = |graph: &Graph| {
            let standard = bincode::config::standard();
            let bytes = bincode::encode_to_vec(graph, standard).unwrap();
            let mut symbols = Vec::new();
            State::export(&mut symbols).unwrap();
            let state_map = &State::import(&mut symbols.as_slice(), None).unwrap();
            let model = &model;
            let context = GammaLoopContextContainer { state_map, model };
            bincode::decode_from_slice_with_context::<_, Graph, _>(&bytes, standard, context)
                .map_err(|error| error.to_string())
        };
        assert!(saved(&graph).is_ok());
        // The second one is a number, which hides the name in it.
        for factor in ["UFO::POLE", "coeff(UFO::POLE)"] {
            graph.overall_factor = symbolica::parse!(factor);
            let error = saved(&graph).err().unwrap();
            assert!(
                error.contains("GammaLoop has no value for graph"),
                "{error}"
            );
        }
    }

    fn generated(
        model: &Model,
        loops: usize,
        orders: Orders,
        grouping: Grouping,
    ) -> Result<Vec<Graph>, String> {
        let process = Process::new(["phi", "phi"], ["phi", "phi"]);
        let request = Request::amplitude(process, Loops::total(loops..=loops)).with_orders(orders);
        let mut definition = ProcessDefinition::new(request);
        definition.grouping = grouping;
        (definition.generate(model, &GlobalSettings::default()))
            .map_err(|error| format!("{error:?}"))
    }

    #[test]
    fn a_generated_graph_with_a_pole_is_refused() {
        test_initialise().unwrap();
        let mut file = phi4(None, 0);
        let one = Orders::new().max("CT", 1);
        for loops in [0, 1] {
            let error = generated(&read(&file), loops, one.clone(), Grouping::None)
                .err()
                .unwrap();
            assert!(error.contains("has the rule 'V_POLE' of role"), "{error}");
        }
        assert_eq!(
            generated(&read(&file), 0, Orders::new(), Grouping::None)
                .unwrap()
                .len(),
            1
        );
        let rules = file["vertex_rules"].as_array_mut().unwrap();
        rules.retain(|rule| rule["name"] != "V_POLE");
        assert_eq!(
            generated(&read(&file), 0, one, Grouping::None)
                .unwrap()
                .len(),
            2
        );
    }

    /// The scheme of a model is none of the schemes here, at any number of loops. The same graphs
    /// without a scheme are accepted, and so is the tree rule with one.
    #[test]
    fn a_counterterm_of_a_stated_scheme_is_refused() {
        test_initialise().unwrap();
        for (scheme, vertex, refused) in [
            (Some("BMHV"), "int_id=V_FINITE", true),
            (Some("BMHV"), r#"num="FINITE""#, true),
            (Some("BMHV"), "", false),
            (None, "int_id=V_FINITE", false),
        ] {
            let model = read(&phi4(scheme, 0));
            for text in [tree(vertex, ""), bubble(vertex)] {
                let mut graph = import(&text, &model).unwrap();
                for lorentz_scheme in [
                    UvLorentzScheme::Conventional,
                    UvLorentzScheme::Ndr,
                    UvLorentzScheme::NdrLarin,
                    UvLorentzScheme::Bmhv,
                ] {
                    for subtract_uv in [true, false] {
                        let uv = UVgenerationSettings {
                            lorentz_scheme,
                            subtract_uv,
                            ..Default::default()
                        };
                        let part = graph.renormalization_part(&model, &uv).err();
                        let cuts = CutStructure::empty(&graph);
                        let settings = GenerationSettings {
                            uv,
                            ..Default::default()
                        };
                        let mut stats = GraphGenerationStats::default();
                        let integrands = graph
                            .parametric_integrands(
                                &model,
                                cuts,
                                vakint().unwrap(),
                                &[],
                                &settings,
                                &mut stats,
                            )
                            .err();
                        for (error, refused) in
                            [(part, refused), (integrands, refused && subtract_uv)]
                        {
                            let error = error.map(|error| format!("{error:?}"));
                            let reason = "has a counterterm of the scheme BMHV";
                            assert!(
                                match &error {
                                    Some(error) => refused && error.contains(reason),
                                    None => !refused,
                                },
                                "{scheme:?} {text} {settings:?}\n{error:?}"
                            );
                        }
                    }
                }
            }
        }
    }

    /// A counterterm that grouping put into a factor of another graph would escape both checks.
    #[test]
    fn grouping_hides_no_counterterm() {
        test_initialise().unwrap();
        let mut file = phi4(Some("BMHV"), 0);
        let rules = file["vertex_rules"].as_array_mut().unwrap();
        rules.retain(|rule| rule["name"] != "V_POLE");
        for _ in 0..2 {
            let model = read(&file);
            for loops in [0, 1] {
                let count = |orders: Orders| {
                    let grouping = Grouping::UpToScalar(GraphGroupingOptions::default());
                    let graphs = generated(&model, loops, orders, grouping).unwrap();
                    let refused = graphs
                        .iter()
                        .filter(|graph| graph.validate_counterterm_scheme().is_err());
                    (graphs.len(), refused.count())
                };
                let (trees, refused) = count(Orders::new());
                assert_eq!(refused, 0);
                let (counterterms, refused) = count(Orders::new().exact("CT", 1));
                assert_eq!(refused, counterterms);
                assert!(trees > 0 && counterterms > 0);
                assert_eq!(
                    count(Orders::new().max("CT", 1)),
                    (trees + counterterms, counterterms)
                );
            }
            file["vertex_rules"].as_array_mut().unwrap().reverse();
        }
    }
}
