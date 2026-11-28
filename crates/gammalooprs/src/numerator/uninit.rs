use std::sync::atomic::{AtomicUsize, Ordering};

use color_eyre::Result;
use feynkit_graph::expressions::GraphExpressions;
use idenso::tensor::SymbolicTensor;
use linnet::half_edge::subgraph::{ModifySubSet, SuBitGraph, SubGraphLike, SubSetOps};
use symbolica_utils::AtomPrintExt;
use tracing::debug;
use tracing::instrument;

use crate::graph::Graph;

use super::{AppliedFeynmanRule, Numerator, UnInit};

static MAXEDGECOUNTER: AtomicUsize = AtomicUsize::new(0);

impl Numerator<UnInit> {
    #[instrument(skip_all, fields(graph=%graph.name,debug_dot=%graph.debug_dot(),subgraph_dot=%graph.dot(subgraph)))]
    #[allow(clippy::wrong_self_convention)]
    pub(crate) fn from_new_graph<S: SubGraphLike>(
        self,
        graph: &Graph,
        subgraph: &S,
    ) -> Result<Numerator<AppliedFeynmanRule>> {
        for (_, eid, _) in graph.underlying.iter_edges_of(subgraph) {
            let _ = MAXEDGECOUNTER.fetch_max(eid.0, Ordering::Relaxed);
        }
        let mut selected: SuBitGraph = graph.underlying.empty_subgraph();
        selected.union_with_iter(subgraph.included_iter());
        self.fill_in_reduced(graph, &selected, &graph.underlying.empty_subgraph())
    }
    #[instrument(skip_all, fields(graph=%graph.name,debug_dot=%graph.debug_dot(),subgraph_dot=%graph.dot(subgraph)))]
    #[allow(clippy::wrong_self_convention)]
    pub(crate) fn fill_in_reduced<S: SubGraphLike + SubSetOps>(
        self,
        graph: &Graph,
        subgraph: &S,
        ignore: &S,
    ) -> Result<Numerator<AppliedFeynmanRule>> {
        let fragments = GraphExpressions::collect_numerator_fragments(
            &graph.underlying,
            subgraph,
            ignore,
            |node, vertex| vertex.scoped_num(node),
            |edge_id, edge| edge.scoped_num(edge_id),
            |edge| edge.is_dummy,
        )?;
        let num = SymbolicTensor::multiply_many_indexed(fragments)?;

        debug!( numerator = %num.expression().to_bare_ordered_string(),"Numerator constructed",);

        Ok(Numerator {
            state: AppliedFeynmanRule::from_tensor(num),
        })
    }
}
