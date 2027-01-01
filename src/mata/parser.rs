//! Mata AST and recursive-descent parser.

use std::rc::Rc;

use super::lexer::{lex, Tok};

#[derive(Debug, Clone, PartialEq)]
pub enum BinOp {
    Add,
    Sub,
    Mul,
    Div,
    Pow,
    Kron,
    CAdd,
    CSub,
    CMul,
    CDiv,
    CPow,
    Eq,
    Ne,
    Lt,
    Gt,
    Le,
    Ge,
    CEq,
    CNe,
    CLt,
    CGt,
    CLe,
    CGe,
    And,
    Or,
    CAnd,
    COr,
    /// `,` column join
    HJoin,
    /// `\` row join
    VJoin,
    /// `..` row range
    RangeRow,
    /// `::` column range
    RangeCol,
}

#[derive(Debug, Clone)]
pub enum Sub {
    All,
    E(Expr),
}

#[derive(Debug, Clone)]
pub enum Expr {
    Num(f64),
    Imag(f64),
    Str(String),
    Var(String),
    Neg(Box<Expr>),
    Not(Box<Expr>),
    Bin(BinOp, Box<Expr>, Box<Expr>),
    Transpose(Box<Expr>),
    Index(Box<Expr>, Vec<Sub>),
    /// `x[| r1,c1 \ r2,c2 |]`
    RangeIndex(Box<Expr>, Vec<Sub>, Vec<Sub>),
    Call(String, Vec<Sub>),
    /// `::name(args)` global/builtin call (bypasses class method lookup)
    GlobalCall(String, Vec<Sub>),
    Member(Box<Expr>, String),
    MethodCall(Box<Expr>, String, Vec<Sub>),
    Assign(Box<Expr>, Box<Expr>),
    Cond(Box<Expr>, Box<Expr>, Box<Expr>),
    /// `&name()` / `&name`
    AddrOf(String),
    /// `&expr` (general pointer to variable or value)
    Addr(Box<Expr>),
    /// `*expr` pointer dereference
    Deref(Box<Expr>),
    /// `(*expr)(args)` indirect call through a pointer
    IndCall(Box<Expr>, Vec<Sub>),
    /// x++ / x-- (is_post = true), and ++x / --x (is_post = false)
    IncDec(Box<Expr>, f64, bool),
}

#[derive(Debug, Clone, Default)]
pub struct TypeSpec {
    pub eltype: String,
    pub org: String,
    pub class_name: Option<String>,
    pub is_external: bool,
}

#[derive(Debug, Clone)]
pub enum Stmt {
    Expr(Expr, usize),
    Decl(TypeSpec, Vec<(String, Option<Expr>)>),
    If(Expr, Box<Stmt>, Option<Box<Stmt>>),
    For(Option<Expr>, Option<Expr>, Option<Expr>, Box<Stmt>),
    While(Expr, Box<Stmt>),
    DoWhile(Box<Stmt>, Expr),
    Block(Vec<Stmt>),
    Return(Option<Expr>),
    Break,
    Continue,
}

#[derive(Debug, Clone)]
pub struct Param {
    pub name: String,
    pub optional: bool,
    pub spec: TypeSpec,
}

#[derive(Debug)]
pub struct FuncDef {
    pub name: String,
    pub class: Option<String>,
    pub params: Vec<Param>,
    pub body: Stmt,
}

#[derive(Debug, Default, Clone)]
pub struct ClassDef {
    pub name: String,
    pub is_struct: bool,
    pub parent: Option<String>,
    pub fields: Vec<(String, TypeSpec)>,
    pub method_names: Vec<String>,
    pub methods: std::collections::HashMap<String, Rc<FuncDef>>,
}

pub enum TopItem {
    Func(FuncDef),
    Class(ClassDef),
    Stmt(Stmt),
}

const TYPE_WORDS: &[&str] = &[
    "real", "complex", "string", "numeric", "transmorphic", "pointer", "void", "class", "struct",
];
const ORG_WORDS: &[&str] = &["matrix", "vector", "rowvector", "colvector", "scalar"];
const MODIFIERS: &[&str] = &["static", "private", "public", "protected", "virtual", "final", "external"];

pub struct Parser {
    toks: Vec<Tok>,
    lines: Vec<usize>,
    pos: usize,
}

type PResult<T> = Result<T, String>;

pub fn parse_program(src: &str) -> PResult<Vec<TopItem>> {
    let lexed = lex(src)?;
    let mut p = Parser { toks: lexed.toks, lines: lexed.lines, pos: 0 };
    let mut items = Vec::new();
    loop {
        p.skip_term();
        if matches!(p.peek(), Tok::Eof) {
            break;
        }
        items.push(p.parse_top()?);
    }
    Ok(items)
}

impl Parser {
    fn peek(&self) -> &Tok {
        &self.toks[self.pos.min(self.toks.len() - 1)]
    }
    fn peek_at(&self, k: usize) -> &Tok {
        &self.toks[(self.pos + k).min(self.toks.len() - 1)]
    }
    fn line(&self) -> usize {
        self.lines[self.pos.min(self.lines.len() - 1)]
    }
    fn bump(&mut self) -> Tok {
        let t = self.toks[self.pos.min(self.toks.len() - 1)].clone();
        if self.pos < self.toks.len() {
            self.pos += 1;
        }
        t
    }
    fn is_op(&self, op: &str) -> bool {
        matches!(self.peek(), Tok::Op(o) if *o == op)
    }
    fn eat_op(&mut self, op: &str) -> bool {
        if self.is_op(op) {
            self.pos += 1;
            true
        } else {
            false
        }
    }
    fn expect_op(&mut self, op: &str) -> PResult<()> {
        if self.eat_op(op) {
            Ok(())
        } else {
            Err(format!(
                "Mata: syntax error on line {}: expected '{op}', found {:?}",
                self.line(),
                self.peek()
            ))
        }
    }
    fn skip_newlines(&mut self) {
        while matches!(self.peek(), Tok::Newline) {
            self.pos += 1;
        }
    }
    fn skip_term(&mut self) {
        while matches!(self.peek(), Tok::Newline | Tok::Semi) {
            self.pos += 1;
        }
    }
    fn ident_is(&self, k: usize, word: &str) -> bool {
        matches!(self.peek_at(k), Tok::Ident(s) if s == word)
    }

    // ---------- top level ----------

    fn parse_top(&mut self) -> PResult<TopItem> {
        // Handle inline `mata: stmt1; mata: stmt2` where a second `mata:` appears after `;`
        if self.ident_is(0, "mata") && matches!(self.peek_at(1), Tok::Op(":")) {
            self.pos += 2;
        }
        // Skip Mata library/environment directives (`mata mosave ...`, `mata mlib ...`, `mata set ...`, `mata clear`, `mata drop ...`)
        if self.ident_is(0, "mata")
            && matches!(
                self.peek_at(1),
                Tok::Ident(w) if matches!(w.as_str(), "mosave" | "mlib" | "set" | "clear" | "drop" | "describe" | "memory" | "query")
            )
        {
            while !matches!(self.peek(), Tok::Newline | Tok::Semi | Tok::Eof) {
                self.pos += 1;
            }
            return Ok(TopItem::Stmt(Stmt::Block(Vec::new())));
        }
        // class or struct definition: class|struct Name { ... } (newline allowed before '{')
        if (self.ident_is(0, "class") || self.ident_is(0, "struct"))
            && matches!(self.peek_at(1), Tok::Ident(_))
        {
            let mut k = 2;
            if self.ident_is(k, "extends") && matches!(self.peek_at(k + 1), Tok::Ident(_)) {
                k += 2;
            }
            while matches!(self.peek_at(k), Tok::Newline) {
                k += 1;
            }
            if matches!(self.peek_at(k), Tok::Op("{")) {
                return Ok(TopItem::Class(self.parse_class()?));
            }
        }
        if let Tok::Ident(w) = self.peek() {
            if (TYPE_WORDS.contains(&w.as_str()) || ORG_WORDS.contains(&w.as_str())
                    || MODIFIERS.contains(&w.as_str()) || w == "function")
                && self.looks_like_func_def()
            {
                return Ok(TopItem::Func(self.parse_func_def()?));
            }
        }
        // function without return type: `name(args)` handled as call statement.
        Ok(TopItem::Stmt(self.parse_stmt()?))
    }

    /// After the type words comes `name (` or `Class :: name (` for a definition.
    fn looks_like_func_def(&self) -> bool {
        let mut j = self.pos;
        loop {
            match &self.toks[j] {
                Tok::Ident(w) if TYPE_WORDS.contains(&w.as_str())
                    || ORG_WORDS.contains(&w.as_str())
                    || MODIFIERS.contains(&w.as_str()) =>
                {
                    let is_class = w == "class" || w == "struct";
                    let is_ptr = w == "pointer";
                    j += 1;
                    if is_class {
                        j += 1;
                    }
                    if is_ptr && matches!(self.toks[j], Tok::Op("(")) {
                        let mut d = 0;
                        while j < self.toks.len() {
                            match self.toks[j] {
                                Tok::Op("(") => d += 1,
                                Tok::Op(")") => {
                                    d -= 1;
                                    if d == 0 {
                                        j += 1;
                                        break;
                                    }
                                }
                                _ => {}
                            }
                            j += 1;
                        }
                    }
                }
                _ => break,
            }
        }
        if matches!(&self.toks[j], Tok::Ident(w) if w == "function") {
            j += 1;
        }
        if !matches!(self.toks[j], Tok::Ident(_)) {
            return false;
        }
        matches!(self.toks[j + 1], Tok::Op("(") | Tok::Op("::"))
    }

    fn parse_type_spec(&mut self) -> TypeSpec {
        let mut spec = TypeSpec::default();
        loop {
            // Stop if this word is actually the variable/parameter name itself
            // (e.g., `real scalar final, ...` where `final` is a parameter name).
            if matches!(
                self.peek_at(1),
                Tok::Op(",") | Tok::Op(")") | Tok::Op("=") | Tok::Op("}") | Tok::Semi | Tok::Newline | Tok::Eof
            ) {
                break;
            }
            match self.peek().clone() {
                Tok::Ident(w) if MODIFIERS.contains(&w.as_str()) => {
                    if w == "external" {
                        spec.is_external = true;
                    }
                    self.pos += 1;
                }
                Tok::Ident(w) if TYPE_WORDS.contains(&w.as_str()) => {
                    self.pos += 1;
                    if w == "class" || w == "struct" {
                        if let Tok::Ident(cn) = self.peek().clone() {
                            self.pos += 1;
                            spec.class_name = Some(cn);
                        }
                        spec.eltype = "class".to_string();
                    } else if w == "pointer" {
                        spec.eltype = "pointer".to_string();
                        if self.is_op("(") {
                            let mut d = 0;
                            while !matches!(self.peek(), Tok::Eof) {
                                match self.peek() {
                                    Tok::Op("(") => d += 1,
                                    Tok::Op(")") => d -= 1,
                                    _ => {}
                                }
                                self.pos += 1;
                                if d == 0 {
                                    break;
                                }
                            }
                        }
                    } else {
                        spec.eltype = w;
                    }
                }
                Tok::Ident(w) if w == "function" => {
                    self.pos += 1;
                }
                Tok::Ident(w) if ORG_WORDS.contains(&w.as_str()) => {
                    self.pos += 1;
                    spec.org = w;
                }
                _ => break,
            }
        }
        spec
    }

    fn parse_class(&mut self) -> PResult<ClassDef> {
        let is_struct = self.ident_is(0, "struct");
        self.pos += 1; // class or struct
        let name = match self.bump() {
            Tok::Ident(s) => s,
            t => return Err(format!("Mata: bad class name {t:?}")),
        };
        let parent = if self.ident_is(0, "extends") {
            self.pos += 1;
            match self.bump() {
                Tok::Ident(p) => Some(p),
                t => return Err(format!("Mata: bad parent class name {t:?}")),
            }
        } else {
            None
        };
        self.skip_newlines();
        self.expect_op("{")?;
        let mut def = ClassDef { name, is_struct, parent, ..Default::default() };
        loop {
            self.skip_term();
            if self.eat_op("}") {
                break;
            }
            if matches!(self.peek(), Tok::Eof) {
                return Err("Mata: unterminated class definition".to_string());
            }
            // C++/Mata access specifier labels: `public:` / `private:` / `protected:`
            if matches!(self.peek(), Tok::Ident(w) if w == "public" || w == "private" || w == "protected")
                && matches!(self.peek_at(1), Tok::Op(":"))
            {
                self.pos += 2;
                continue;
            }
            let spec = self.parse_type_spec();
            loop {
                let fname = match self.bump() {
                    Tok::Ident(s) => s,
                    t => {
                        return Err(format!(
                            "Mata: bad member declaration on line {}: {t:?}",
                            self.line()
                        ))
                    }
                };
                if self.is_op("(") {
                    // method prototype: skip balanced parens
                    let mut d = 0;
                    loop {
                        match self.peek() {
                            Tok::Op("(") => d += 1,
                            Tok::Op(")") => d -= 1,
                            Tok::Eof => break,
                            _ => {}
                        }
                        self.pos += 1;
                        if d == 0 {
                            break;
                        }
                    }
                    def.method_names.push(fname);
                } else {
                    def.fields.push((fname, spec.clone()));
                }
                if !self.eat_op(",") {
                    break;
                }
                self.skip_newlines();
            }
        }
        Ok(def)
    }

    fn parse_func_def(&mut self) -> PResult<FuncDef> {
        let _ret = self.parse_type_spec();
        let first = match self.bump() {
            Tok::Ident(s) => s,
            t => return Err(format!("Mata: bad function name {t:?} on line {}", self.line())),
        };
        let (class, name) = if self.eat_op("::") {
            let m = match self.bump() {
                Tok::Ident(s) => s,
                t => return Err(format!("Mata: bad method name {t:?}")),
            };
            (Some(first), m)
        } else {
            (None, first)
        };
        self.expect_op("(")?;
        let mut params = Vec::new();
        let mut optional = false;
        loop {
            self.skip_newlines();
            if self.eat_op(")") {
                break;
            }
            if self.eat_op("|") {
                optional = true;
                continue;
            }
            if self.eat_op(",") {
                continue;
            }
            let spec = self.parse_type_spec();
            self.skip_newlines();
            let pname = match self.bump() {
                Tok::Ident(s) => s,
                t => {
                    return Err(format!(
                        "Mata: bad parameter {t:?} in {name}() on line {}",
                        self.line()
                    ))
                }
            };
            params.push(Param { name: pname, optional, spec });
        }
        // body: `{ ... }` possibly on the next line, or a single statement
        let save = self.pos;
        self.skip_newlines();
        let body = if self.is_op("{") {
            self.parse_stmt()?
        } else {
            self.pos = save;
            self.parse_stmt()?
        };
        Ok(FuncDef { name, class, params, body })
    }

    // ---------- statements ----------

    fn end_stmt(&mut self) -> PResult<()> {
        match self.peek() {
            Tok::Newline | Tok::Semi => {
                self.pos += 1;
                Ok(())
            }
            Tok::Op("}") | Tok::Eof => Ok(()),
            t => Err(format!(
                "Mata: syntax error on line {}: unexpected {:?}",
                self.line(),
                t
            )),
        }
    }

    fn parse_stmt(&mut self) -> PResult<Stmt> {
        self.skip_term();
        let line = self.line();
        match self.peek().clone() {
            Tok::Op("{") => {
                self.pos += 1;
                let mut stmts = Vec::new();
                loop {
                    self.skip_term();
                    if self.eat_op("}") {
                        break;
                    }
                    if matches!(self.peek(), Tok::Eof) {
                        return Err("Mata: unterminated block".to_string());
                    }
                    stmts.push(self.parse_stmt()?);
                }
                Ok(Stmt::Block(stmts))
            }
            Tok::Ident(w) => match w.as_str() {
                "pragma" => {
                    self.pos += 1;
                    while !matches!(self.peek(), Tok::Newline | Tok::Semi | Tok::Op("}") | Tok::Eof) {
                        self.pos += 1;
                    }
                    self.skip_term();
                    Ok(Stmt::Block(Vec::new()))
                }
                "if" if matches!(self.peek_at(1), Tok::Op("(")) => {
                    self.pos += 1;
                    self.expect_op("(")?;
                    let cond = self.parse_expr(true)?;
                    self.expect_op(")")?;
                    self.skip_newlines();
                    let then = self.parse_stmt()?;
                    // optional else (possibly on a following line)
                    let save = self.pos;
                    self.skip_term();
                    if self.ident_is(0, "else") {
                        self.pos += 1;
                        self.skip_newlines();
                        let els = self.parse_stmt()?;
                        Ok(Stmt::If(cond, Box::new(then), Some(Box::new(els))))
                    } else {
                        self.pos = save;
                        Ok(Stmt::If(cond, Box::new(then), None))
                    }
                }
                "for" if matches!(self.peek_at(1), Tok::Op("(")) => {
                    self.pos += 2;
                    let init = if matches!(self.peek(), Tok::Semi) { None } else { Some(self.parse_expr(true)?) };
                    if !matches!(self.bump(), Tok::Semi) {
                        return Err(format!("Mata: for(;;) syntax error on line {line}"));
                    }
                    let cond = if matches!(self.peek(), Tok::Semi) { None } else { Some(self.parse_expr(true)?) };
                    if !matches!(self.bump(), Tok::Semi) {
                        return Err(format!("Mata: for(;;) syntax error on line {line}"));
                    }
                    let incr = if self.is_op(")") { None } else { Some(self.parse_expr(true)?) };
                    self.expect_op(")")?;
                    self.skip_newlines();
                    let body = self.parse_stmt()?;
                    Ok(Stmt::For(init, cond, incr, Box::new(body)))
                }
                "while" if matches!(self.peek_at(1), Tok::Op("(")) => {
                    self.pos += 1;
                    self.expect_op("(")?;
                    let cond = self.parse_expr(true)?;
                    self.expect_op(")")?;
                    self.skip_newlines();
                    let body = self.parse_stmt()?;
                    Ok(Stmt::While(cond, Box::new(body)))
                }
                "do" => {
                    self.pos += 1;
                    self.skip_newlines();
                    let body = self.parse_stmt()?;
                    self.skip_term();
                    if !self.ident_is(0, "while") {
                        return Err(format!("Mata: do without while on line {line}"));
                    }
                    self.pos += 1;
                    self.expect_op("(")?;
                    let cond = self.parse_expr(true)?;
                    self.expect_op(")")?;
                    self.end_stmt()?;
                    Ok(Stmt::DoWhile(Box::new(body), cond))
                }
                "return" => {
                    self.pos += 1;
                    if matches!(self.peek(), Tok::Newline | Tok::Semi | Tok::Eof | Tok::Op("}")) {
                        self.end_stmt()?;
                        return Ok(Stmt::Return(None));
                    }
                    let e = self.parse_expr(true)?;
                    self.end_stmt()?;
                    Ok(Stmt::Return(Some(e)))
                }
                "break" => {
                    self.pos += 1;
                    self.end_stmt()?;
                    Ok(Stmt::Break)
                }
                "continue" => {
                    self.pos += 1;
                    self.end_stmt()?;
                    Ok(Stmt::Continue)
                }
                _ if (TYPE_WORDS.contains(&w.as_str())
                    && (w == "pointer" || !matches!(self.peek_at(1), Tok::Op("("))))
                    || (MODIFIERS.contains(&w.as_str())
                        && matches!(self.peek_at(1), Tok::Ident(_)))
                    || (ORG_WORDS.contains(&w.as_str())
                        && matches!(self.peek_at(1), Tok::Ident(_))) =>
                {
                    let spec = self.parse_type_spec();
                    let mut names = Vec::new();
                    loop {
                        let n = match self.bump() {
                            Tok::Ident(s) => s,
                            t => {
                                let ctx: Vec<String> = self.toks[self.pos.saturating_sub(6)..(self.pos + 3).min(self.toks.len())].iter().map(|x| format!("{x:?}")).collect();
                                return Err(format!(
                                    "Mata: bad declaration on line {line}: {t:?} near [{}]",
                                    ctx.join(" ")
                                ));
                            }
                        };
                        let init = if self.eat_op("=") { Some(self.parse_expr(false)?) } else { None };
                        names.push((n, init));
                        if !self.eat_op(",") {
                            break;
                        }
                        self.skip_newlines();
                    }
                    self.end_stmt()?;
                    Ok(Stmt::Decl(spec, names))
                }
                _ => {
                    let e = self.parse_expr(true)?;
                    self.end_stmt()?;
                    Ok(Stmt::Expr(e, line))
                }
            },
            _ => {
                let e = self.parse_expr(true)?;
                self.end_stmt()?;
                Ok(Stmt::Expr(e, line))
            }
        }
    }

    // ---------- expressions ----------
    // Precedence (low -> high): `=`  <  `\`  <  `,`  <  `?:`  <  `|` `:|`  <  `&` `:&`
    //   <  comparisons  <  `..` `::`  <  `+ -`  <  `* /`  <  `#`  <  unary  <  `^`  <  postfix

    /// `allow_comma`: whether the top-level `,` / `\` joins are part of the expression
    /// (false inside call arguments and subscripts, where they are separators).
    pub fn parse_expr(&mut self, allow_comma: bool) -> PResult<Expr> {
        self.parse_assign(allow_comma)
    }

    fn parse_assign(&mut self, comma: bool) -> PResult<Expr> {
        let lhs = self.parse_join(comma)?;
        if self.is_op("=") {
            self.pos += 1;
            self.skip_newlines();
            let rhs = self.parse_assign(comma)?;
            return Ok(Expr::Assign(Box::new(lhs), Box::new(rhs)));
        }
        Ok(lhs)
    }

    fn parse_join(&mut self, comma: bool) -> PResult<Expr> {
        // row join `\` (only where comma joins are allowed)
        let mut lhs = if comma { self.parse_colj()? } else { self.parse_ternary()? };
        while self.is_op("\\") {
            self.pos += 1;
            self.skip_newlines();
            let rhs = if comma { self.parse_colj()? } else { self.parse_ternary()? };
            lhs = Expr::Bin(BinOp::VJoin, Box::new(lhs), Box::new(rhs));
        }
        Ok(lhs)
    }

    fn parse_colj(&mut self) -> PResult<Expr> {
        let mut lhs = self.parse_ternary()?;
        while self.is_op(",") {
            self.pos += 1;
            self.skip_newlines();
            let rhs = self.parse_ternary()?;
            lhs = Expr::Bin(BinOp::HJoin, Box::new(lhs), Box::new(rhs));
        }
        Ok(lhs)
    }

    fn parse_ternary(&mut self) -> PResult<Expr> {
        let cond = self.parse_or()?;
        if self.is_op("?") {
            self.pos += 1;
            self.skip_newlines();
            let a = self.parse_assign(true)?;
            self.skip_newlines();
            self.expect_op(":")?;
            self.skip_newlines();
            let b = self.parse_join(false)?;
            return Ok(Expr::Cond(Box::new(cond), Box::new(a), Box::new(b)));
        }
        Ok(cond)
    }

    fn parse_or(&mut self) -> PResult<Expr> {
        let mut lhs = self.parse_and()?;
        loop {
            let op = if self.is_op("|") || self.is_op("||") {
                BinOp::Or
            } else if self.is_op(":|") {
                BinOp::COr
            } else {
                break;
            };
            self.pos += 1;
            self.skip_newlines();
            let rhs = self.parse_and()?;
            lhs = Expr::Bin(op, Box::new(lhs), Box::new(rhs));
        }
        Ok(lhs)
    }

    fn parse_and(&mut self) -> PResult<Expr> {
        let mut lhs = self.parse_cmp()?;
        loop {
            let op = if self.is_op("&") || self.is_op("&&") {
                BinOp::And
            } else if self.is_op(":&") {
                BinOp::CAnd
            } else {
                break;
            };
            self.pos += 1;
            self.skip_newlines();
            let rhs = self.parse_cmp()?;
            lhs = Expr::Bin(op, Box::new(lhs), Box::new(rhs));
        }
        Ok(lhs)
    }

    fn parse_cmp(&mut self) -> PResult<Expr> {
        let mut lhs = self.parse_range()?;
        loop {
            let op = match self.peek() {
                Tok::Op("==") => BinOp::Eq,
                Tok::Op("!=") | Tok::Op("~=") => BinOp::Ne,
                Tok::Op("<") => BinOp::Lt,
                Tok::Op(">") => BinOp::Gt,
                Tok::Op("<=") => BinOp::Le,
                Tok::Op(">=") => BinOp::Ge,
                Tok::Op(":==") => BinOp::CEq,
                Tok::Op(":!=") | Tok::Op(":~=") => BinOp::CNe,
                Tok::Op(":<") => BinOp::CLt,
                Tok::Op(":>") => BinOp::CGt,
                Tok::Op(":<=") => BinOp::CLe,
                Tok::Op(":>=") => BinOp::CGe,
                _ => break,
            };
            self.pos += 1;
            self.skip_newlines();
            let rhs = self.parse_range()?;
            lhs = Expr::Bin(op, Box::new(lhs), Box::new(rhs));
        }
        Ok(lhs)
    }

    fn parse_range(&mut self) -> PResult<Expr> {
        let mut lhs = self.parse_add()?;
        loop {
            let op = if self.is_op("..") {
                BinOp::RangeRow
            } else if self.is_op("::") {
                BinOp::RangeCol
            } else {
                break;
            };
            self.pos += 1;
            let rhs = self.parse_add()?;
            lhs = Expr::Bin(op, Box::new(lhs), Box::new(rhs));
        }
        Ok(lhs)
    }

    fn parse_add(&mut self) -> PResult<Expr> {
        let mut lhs = self.parse_mul()?;
        loop {
            let op = match self.peek() {
                Tok::Op("+") => BinOp::Add,
                Tok::Op("-") => BinOp::Sub,
                Tok::Op(":+") => BinOp::CAdd,
                Tok::Op(":-") => BinOp::CSub,
                _ => break,
            };
            self.pos += 1;
            self.skip_newlines();
            let rhs = self.parse_mul()?;
            lhs = Expr::Bin(op, Box::new(lhs), Box::new(rhs));
        }
        Ok(lhs)
    }

    fn parse_mul(&mut self) -> PResult<Expr> {
        let mut lhs = self.parse_kron()?;
        loop {
            let op = match self.peek() {
                Tok::Op("*") => BinOp::Mul,
                Tok::Op("/") => BinOp::Div,
                Tok::Op(":*") => BinOp::CMul,
                Tok::Op(":/") => BinOp::CDiv,
                _ => break,
            };
            self.pos += 1;
            self.skip_newlines();
            let rhs = self.parse_kron()?;
            lhs = Expr::Bin(op, Box::new(lhs), Box::new(rhs));
        }
        Ok(lhs)
    }

    fn parse_kron(&mut self) -> PResult<Expr> {
        let mut lhs = self.parse_unary()?;
        while self.is_op("#") {
            self.pos += 1;
            let rhs = self.parse_unary()?;
            lhs = Expr::Bin(BinOp::Kron, Box::new(lhs), Box::new(rhs));
        }
        Ok(lhs)
    }

    fn parse_unary(&mut self) -> PResult<Expr> {
        match self.peek() {
            Tok::Op("-") => {
                self.pos += 1;
                let e = self.parse_unary()?;
                Ok(Expr::Neg(Box::new(e)))
            }
            Tok::Op("+") => {
                self.pos += 1;
                self.parse_unary()
            }
            Tok::Op("!") | Tok::Op("~") => {
                self.pos += 1;
                let e = self.parse_unary()?;
                Ok(Expr::Not(Box::new(e)))
            }
            Tok::Op("++") | Tok::Op("--") => {
                let d = if self.is_op("++") { 1.0 } else { -1.0 };
                self.pos += 1;
                let e = self.parse_unary()?;
                Ok(Expr::IncDec(Box::new(e), d, false))
            }
            Tok::Op("*") => {
                self.pos += 1;
                let e = self.parse_unary()?;
                Ok(Expr::Deref(Box::new(e)))
            }
            Tok::Op("&") => {
                self.pos += 1;
                if matches!(self.peek(), Tok::Ident(_))
                    && matches!(self.peek_at(1), Tok::Op("("))
                    && matches!(self.peek_at(2), Tok::Op(")"))
                {
                    let Tok::Ident(name) = self.bump() else { unreachable!() };
                    self.pos += 2; // ()
                    Ok(Expr::AddrOf(name))
                } else {
                    let e = self.parse_unary()?;
                    Ok(Expr::Addr(Box::new(e)))
                }
            }
            _ => self.parse_pow(),
        }
    }

    fn parse_pow(&mut self) -> PResult<Expr> {
        let base = self.parse_postfix()?;
        let op = match self.peek() {
            Tok::Op("^") => BinOp::Pow,
            Tok::Op(":^") => BinOp::CPow,
            _ => return Ok(base),
        };
        self.pos += 1;
        // right associative; exponent may carry a unary minus
        let exp = self.parse_unary_pow()?;
        Ok(Expr::Bin(op, Box::new(base), Box::new(exp)))
    }

    fn parse_unary_pow(&mut self) -> PResult<Expr> {
        if self.is_op("-") {
            self.pos += 1;
            let e = self.parse_unary_pow()?;
            return Ok(Expr::Neg(Box::new(e)));
        }
        self.parse_pow()
    }

    fn parse_args(&mut self, close: &str) -> PResult<Vec<Sub>> {
        let mut args = Vec::new();
        if self.eat_op(close) {
            return Ok(args);
        }
        loop {
            if self.is_op(",") || self.is_op(close) {
                args.push(Sub::All);
            } else {
                args.push(Sub::E(self.parse_expr(false)?));
            }
            if self.eat_op(",") {
                if self.is_op(close) {
                    args.push(Sub::All);
                    self.pos += 1;
                    break;
                }
                continue;
            }
            self.expect_op(close)?;
            break;
        }
        Ok(args)
    }

    fn parse_postfix(&mut self) -> PResult<Expr> {
        let mut e = self.parse_primary()?;
        loop {
            match self.peek() {
                Tok::Op("[|") => {
                    self.pos += 1;
                    let (a, b) = self.parse_range_sub()?;
                    e = Expr::RangeIndex(Box::new(e), a, b);
                }
                Tok::Op("[") => {
                    self.pos += 1;
                    let subs = self.parse_args("]")?;
                    e = Expr::Index(Box::new(e), subs);
                }
                Tok::Op("'") => {
                    self.pos += 1;
                    e = Expr::Transpose(Box::new(e));
                    // Mata allows implicit multiplication after transpose: `X'X`, `G'G`, `e'e`.
                    let is_implicit_mul = match self.peek() {
                        Tok::Op("(") => true,
                        Tok::Ident(w) => !matches!(
                            w.as_str(),
                            "if" | "else" | "for" | "while" | "do" | "return" | "break" | "continue"
                        ),
                        _ => false,
                    };
                    if is_implicit_mul {
                        let rhs = self.parse_pow()?;
                        e = Expr::Bin(BinOp::Mul, Box::new(e), Box::new(rhs));
                    }
                }
                Tok::Op("(") if matches!(e, Expr::Deref(_) | Expr::AddrOf(_) | Expr::Index(..) | Expr::Member(..)) => {
                    self.pos += 1;
                    let args = self.parse_args(")")?;
                    e = Expr::IndCall(Box::new(e), args);
                }
                Tok::Op("->") => {
                    self.pos += 1;
                    let name = match self.bump() {
                        Tok::Ident(s) => s,
                        t => return Err(format!("Mata: bad member {t:?} on line {}", self.line())),
                    };
                    let deref = Expr::Deref(Box::new(e));
                    if self.is_op("(") {
                        self.pos += 1;
                        let args = self.parse_args(")")?;
                        e = Expr::MethodCall(Box::new(deref), name, args);
                    } else {
                        e = Expr::Member(Box::new(deref), name);
                    }
                }
                Tok::Op(".") => {
                    self.pos += 1;
                    let name = match self.bump() {
                        Tok::Ident(s) => s,
                        t => return Err(format!("Mata: bad member {t:?} on line {}", self.line())),
                    };
                    if self.is_op("(") {
                        self.pos += 1;
                        let args = self.parse_args(")")?;
                        e = Expr::MethodCall(Box::new(e), name, args);
                    } else {
                        e = Expr::Member(Box::new(e), name);
                    }
                }
                Tok::Op("++") | Tok::Op("--") if matches!(e, Expr::Var(_) | Expr::Member(..) | Expr::Index(..)) => {
                    let d = if self.is_op("++") { 1.0 } else { -1.0 };
                    self.pos += 1;
                    e = Expr::IncDec(Box::new(e), d, true);
                }
                _ => break,
            }
        }
        Ok(e)
    }

    fn parse_range_sub(&mut self) -> PResult<(Vec<Sub>, Vec<Sub>)> {
        // r1, c1 \ r2, c2 |]
        let mut parts: Vec<Vec<Sub>> = Vec::new();
        let mut cur: Vec<Sub> = Vec::new();
        loop {
            if self.is_op("|]") {
                self.pos += 1;
                parts.push(std::mem::take(&mut cur));
                break;
            }
            if self.is_op(",") {
                cur.push(Sub::All);
                self.pos += 1;
                continue;
            }
            if self.is_op("\\") {
                parts.push(std::mem::take(&mut cur));
                self.pos += 1;
                continue;
            }
            cur.push(Sub::E(self.parse_ternary()?));
            if self.is_op(",") {
                self.pos += 1;
            }
        }
        if parts.len() == 1 {
            // x[|i,j|] (one element) or x[|M|] where M holds the corner coordinates
            return Ok((parts.pop().unwrap(), Vec::new()));
        }
        if parts.len() != 2 {
            return Err("Mata: range subscript [| |] needs 'r1,c1 \\ r2,c2'".to_string());
        }
        let b = parts.pop().unwrap();
        let a = parts.pop().unwrap();
        Ok((a, b))
    }

    fn parse_primary(&mut self) -> PResult<Expr> {
        let line = self.line();
        match self.bump() {
            Tok::Num(v) => Ok(Expr::Num(v)),
            Tok::Imag(v) => Ok(Expr::Imag(v)),
            Tok::Str(s) => Ok(Expr::Str(s)),
            Tok::Op("::") => {
                let name = match self.bump() {
                    Tok::Ident(s) => s,
                    t => return Err(format!("Mata: expected function name after '::' on line {line}, found {t:?}")),
                };
                self.expect_op("(")?;
                let args = self.parse_args(")")?;
                Ok(Expr::GlobalCall(name, args))
            }
            Tok::Ident(name) => {
                if self.is_op("(") {
                    self.pos += 1;
                    let args = self.parse_args(")")?;
                    Ok(Expr::Call(name, args))
                } else {
                    Ok(Expr::Var(name))
                }
            }
            Tok::Op("(") => {
                // C/Mata `(void) expr` discard cast
                if self.ident_is(0, "void") && matches!(self.peek_at(1), Tok::Op(")")) {
                    self.pos += 2;
                    return self.parse_unary();
                }
                let e = self.parse_expr(true)?;
                self.expect_op(")")?;
                Ok(e)
            }
            t => Err(format!("Mata: syntax error on line {line}: unexpected {t:?}")),
        }
    }
}
